import pickle
import shutil
import os,copy
import re
import tempfile
import time
import zlib
import psutil

from multiprocessing import Process, get_start_method
from multiprocessing.connection import wait
from Bio import SeqIO


from src.qc_computations import classify_fsm, full_length_quantification, process_rts, isoform_expression_info #type: ignore
from src.qc_pipeline import run
from src.parsers import reference_parser
from src.helpers import (
    align_isoforms, use_aligned_isoforms, get_corr_filenames, get_class_junc_filenames, get_isoform_hits_name, get_pickle_filename, rename_novel_genes, 
    get_supplementary_name, get_unmapped_name, get_corr_bam_name, sort_and_index_alignment, is_alignment_file, is_fastq_file, read_fasta_fastq, uncompressed_size, warn_supplementary, warn_unmapped)
from src.qc_output import (
    cleanup, generate_report, generate_tusco_report, write_classification_output, write_isoform_hits, write_junction_output, write_omitted_isoforms, write_collapsed_GFF_with_CDS)
from src.module_logging import qc_logger

# TODO: Create a special logging for the parallelization, to handle the individual logs of the splits into  their own files

def get_split_dir(outdir,prefix):
    split_prefix=os.path.join(os.path.abspath(outdir), prefix)
    split_directory = split_prefix+'_splits/'
    return split_directory

def natural_sort_key(s):
    return [int(c) if c.isdigit() else c.lower() for c in re.split(r'(\d+)', s)]

def split_fasta_input(isoforms, split_root_dir, chunks):
    """
    Split a FASTA or FASTQ file (or a BAM/SAM of unaligned reads) into at most `chunks` FASTA files,
    one per directory in split_root_dir.

    :return: list of (chunk directory, chunk FASTA file)
    """
    # FASTA or FASTQ input, streamed in one pass (read files can be very large). Sequences are written
    # in input order, and a new chunk starts once ~file_size/chunks bytes of input have been read,
    # as in the GTF branch. Chunks are written as FASTA: FASTQ qualities are not used downstream.
    # Gzipped input uses its uncompressed size, so it is split exactly like the decompressed file.
    # A BAM/SAM of unaligned reads is split like the same reads in FASTQ, measured in a first pass.
    if is_alignment_file(isoforms):
        is_fastq = True
        file_size = sum(len(title) + 2 * len(seq) + 6 for title, seq in read_fasta_fastq(isoforms))
    else:
        is_fastq = is_fastq_file(isoforms)
        file_size = uncompressed_size(isoforms)
    target_chunk_bytes = max(1, file_size // chunks + (1 if file_size % chunks else 0))

    split_outs = []
    current_f = None
    current_chunk_bytes = 0
    try:
        for title, seq in read_fasta_fastq(isoforms):
            if current_f is None or (current_chunk_bytes >= target_chunk_bytes and len(split_outs) < chunks):
                if current_f is not None:
                    current_f.close()
                d = os.path.join(split_root_dir, str(len(split_outs)))
                os.makedirs(d, exist_ok=True)
                current_f = open(os.path.join(d, os.path.basename(isoforms) + '.split' + str(len(split_outs))), 'w')
                split_outs.append((os.path.abspath(d), current_f.name))
                current_chunk_bytes = 0
            current_f.write(f">{title}\n{seq}\n")
            # Size of the record in the input file: header, sequence (+ '+' line and qualities in FASTQ)
            current_chunk_bytes += len(title) + 2 + (2 * len(seq) + 4 if is_fastq else len(seq) + 1)
    finally:
        if current_f is not None and not current_f.closed:
            current_f.close()

    if not split_outs:
        qc_logger.error(f"Input file '{isoforms}' contains no sequences.")
        raise ValueError(f"Input file '{isoforms}' contains no sequences.")
    return split_outs

def split_aligned_input(args, split_root_dir: str, genome_dict: dict | None = None) -> list[tuple[str, str]]:
    """
    Split an aligned BAM/SAM input into at most args.chunks SAM files, one per directory in
    split_root_dir. The input is written as one SAM and checked against the genome once. Each chunk
    gets the header and all the records of its isoforms as its own corrected SAM, so the chunk uses
    it instead of aligning. An isoform goes to the chunk given by a hash of its name: its records
    (primary, secondary, supplementary) need not be adjacent, as in a BAM sorted by position, and no
    table of all the names is kept in memory. Chunks that get no records are not run.

    :param args: QC arguments (isoforms, output, chunks, cpus, refFasta, strand_source)
    :param split_root_dir: directory for the chunks
    :param genome_dict: genome read by read_shared_inputs, or None to read the lengths from refFasta
    :return: list of (chunk directory, chunk SAM file)
    :raises ValueError: if the input has no alignment records
    """
    if genome_dict is None:
        genome_lengths = {record.name: len(record) for record in SeqIO.parse(args.refFasta, 'fasta')}
    else:
        genome_lengths = {name: len(record) for name, record in genome_dict.items()}
    # The whole SAM is removed with split_root_dir
    _, all_sam, _, _, _ = get_corr_filenames(split_root_dir, args.output)
    use_aligned_isoforms(all_sam, args.cpus, args.isoforms, genome_lengths, args.strand_source)

    chunk_outs = []
    for i in range(args.chunks):
        chunk_dir = os.path.abspath(os.path.join(split_root_dir, str(i)))
        os.makedirs(chunk_dir, exist_ok=True)
        chunk_outs.append((chunk_dir, get_corr_filenames(chunk_dir, args.output)[1]))
    n_records = [0] * args.chunks
    split_sams = [open(chunk_sam, 'w') for _, chunk_sam in chunk_outs]
    with open(all_sam) as h:
        for line in h:
            if line.startswith('@'):
                for f in split_sams:
                    f.write(line)
            else:
                i = zlib.crc32(line.split('\t', 1)[0].encode()) % args.chunks
                split_sams[i].write(line)
                n_records[i] += 1
    for f in split_sams:
        f.close()

    split_outs = [out for out, n in zip(chunk_outs, n_records) if n > 0]
    if not split_outs:
        qc_logger.error(f"Input file '{args.isoforms}' contains no alignments.")
        raise ValueError(f"Input file '{args.isoforms}' contains no alignments.")

    return split_outs

# Root, limit, usage and file-cache names of each cgroup memory layout
CGROUP_MEMORY_LAYOUTS = {
    'memory': ('/sys/fs/cgroup/memory', 'memory.limit_in_bytes', 'memory.usage_in_bytes',
               ('total_inactive_file', 'total_active_file')),  # cgroup v1
    '': ('/sys/fs/cgroup', 'memory.max', 'memory.current',
         ('inactive_file', 'active_file')),  # cgroup v2
}

def read_cgroup_value(path):
    """Return the integer in a cgroup file, or None if it is missing or 'max'."""
    try:
        with open(path) as f:
            value = int(f.read().strip())
    except (OSError, ValueError):
        value = None
    return value

def read_cgroup_stat(path, key):
    """Return one field of a cgroup memory.stat file, or 0 if it is missing."""
    try:
        with open(path) as f:
            fields = dict(line.split() for line in f if len(line.split()) == 2)
    except OSError:
        fields = {}
    return int(fields.get(key, 0))

def read_cgroup_memory():
    """
    Return (used, limit) in bytes for the most restrictive memory cgroup that
    holds this process, or None if no limit is set. SLURM sets --mem on the job
    or step cgroup, not on the task cgroup of the process, so the cgroups above
    it are checked too. The file cache (the files that were read, such as the
    genome or the SAM) can be reclaimed by the kernel, so it is not counted as
    used.
    """
    result = None
    try:
        with open('/proc/self/cgroup') as f:
            cgroup_lines = f.read().splitlines()
    except OSError:
        cgroup_lines = []
    total_memory = psutil.virtual_memory().total
    for line in cgroup_lines:
        _, controllers, path = line.split(':', 2)
        controller = 'memory' if 'memory' in controllers.split(',') else controllers
        if result is None and controller in CGROUP_MEMORY_LAYOUTS:
            root, limit_name, usage_name, cache_names = CGROUP_MEMORY_LAYOUTS[controller]
            directory = root + path.rstrip('/')
            while directory.startswith(root):
                limit = read_cgroup_value(os.path.join(directory, limit_name))
                usage = read_cgroup_value(os.path.join(directory, usage_name))
                # An unlimited cgroup reports 'max' (v2) or a huge number (v1)
                if (limit is not None and usage is not None and limit < total_memory
                        and (result is None or limit < result[1])):
                    stat_file = os.path.join(directory, 'memory.stat')
                    file_cache = sum(read_cgroup_stat(stat_file, name) for name in cache_names)
                    result = (max(0, usage - file_cache), limit)
                directory = os.path.dirname(directory)
    return result

def memory_use_percent():
    """
    Percentage of memory in use: the larger of the use of the whole machine and,
    inside a cgroup with a memory limit (a SLURM job with --mem, for instance),
    the use of that cgroup against its limit.
    """
    percent = psutil.virtual_memory().percent
    cgroup_memory = read_cgroup_memory()
    if cgroup_memory is not None:
        used, limit = cgroup_memory
        percent = max(percent, round(100 * used / limit, 1))
    return percent

def chunk_cpu_plan(cpus, n_chunks, available_cpus):
    """
    Share the CPUs of the run among the chunks that run at the same time.

    -t is the CPU budget of the whole run, limited to the CPUs this process may
    use. A chunk classifies on one CPU, but STAR, the TSS ratio and the ORF
    prediction use all the CPUs the chunk is given, so the chunks that run at
    once share the budget instead of getting all of it each.

    :return: (chunks that run at once, CPUs of each chunk)
    """
    budget = max(1, min(cpus, available_cpus))
    max_workers = max(1, min(budget, n_chunks))
    return max_workers, max(1, budget // max_workers)

def available_cpu_count():
    """
    Number of CPUs this process may use: those of its affinity mask (a SLURM
    allocation, a container limited with --cpuset-cpus, taskset...) when the
    system tells it, or else every CPU of the machine.
    """
    if hasattr(os, 'sched_getaffinity'):
        result = len(os.sched_getaffinity(0))
    else:
        result = psutil.cpu_count(logical=True) or 1
    return result

def run_workers(workers, max_workers, shared_inputs):
    """
    Run each worker in its own process, at most max_workers at the same time,
    starting a new one only while the memory in use, against the job's limit
    when there is one, stays below 85 % (or when none is running).

    :param workers: list of (label, function, arguments) to run as function(*arguments)
    :param max_workers: number of workers that may run at the same time (at least 1)
    :param shared_inputs: whether the workers share inputs already read by this
                          process (forked workers); otherwise each reads its own
                          and the launches are spaced to let memory settle
    :raises RuntimeError: if any worker ends with a non-zero exit code
    """
    pending = list(workers)
    active = []
    launched = []
    while pending or active:
        active = [(label, p) for label, p in active if p.is_alive()]
        mem_percent = memory_use_percent()
        can_launch_mem = mem_percent < 85 or len(active) == 0
        if pending and len(active) < max_workers and can_launch_mem:
            label, target, target_args = pending.pop(0)
            qc_logger.info(f"Launching worker on {label} (Active workers: {len(active)+1}, "
                           f"Mem usage: {mem_percent}%)")
            p = Process(target=target, args=target_args)
            p.start()
            active.append((label, p))
            launched.append((label, p))
            # Brief pause to let memory initialize before spawning another worker.
            # Only a worker that reads its own genome and reference needs it
            if not shared_inputs:
                time.sleep(2)
        else:
            # Wait for resources to free up: until a worker ends, checking
            # again at least every second
            wait([p.sentinel for _, p in active], timeout=1)
    failed = []
    for label, p in launched:
        p.join()
        if p.exitcode != 0:
            failed.append(label)
    if failed:
        raise RuntimeError(f"These runs failed: {', '.join(failed)}. See their logs.")

def read_shared_inputs(args):
    """
    Read the genome and parse the reference annotation once for all the chunks.
    Forked workers share them with this process instead of reading them again.
    With another start method they would be pickled for every worker, so None
    is returned and each worker reads its own, as before.
    """
    genome_dict, reference = None, None
    if get_start_method() == 'fork':
        qc_logger.info(f"Reading genome fasta {args.refFasta}")
        genome_dict = dict((r.name, r) for r in SeqIO.parse(open(args.refFasta), 'fasta'))
        # The genePred written by reference_parser is only needed while parsing
        with tempfile.TemporaryDirectory(dir=args.dir) as ref_dir:
            os.makedirs(os.path.join(ref_dir, 'logs'))
            reference = reference_parser(args.refGTF, ref_dir, args.output,
                                         list(genome_dict.keys()), args.genename,
                                         args.isoAnnotLite)
    return genome_dict, reference

def split_input_run(args, outdir, genome_dict=None, reference=None):
    SPLIT_ROOT_DIR = outdir
    if os.path.exists(SPLIT_ROOT_DIR):
        qc_logger.warning(f"{SPLIT_ROOT_DIR} directory already exists!")
    else:
        os.makedirs(SPLIT_ROOT_DIR)

    if not (args.fasta or args.aligned):
        file_size = os.path.getsize(args.isoforms)
        target_chunk_bytes = max(1, file_size // args.chunks + (1 if file_size % args.chunks else 0))

        split_outs = []
        chunk_index = 0
        current_chunk_bytes = 0
        has_primary_feature = False
        has_non_comment_record = False
        
        d = os.path.join(SPLIT_ROOT_DIR, str(chunk_index))
        os.makedirs(d, exist_ok=True)
        current_f = open(os.path.join(d, os.path.basename(args.isoforms) + '.split' + str(chunk_index)), 'w')
        split_outs.append((os.path.abspath(d), current_f.name))

        primary_features = ('\ttranscript\t', '\tmRNA\t', '\tmatch\t', '\tcDNA_match\t')

        try:
            with open(args.isoforms, 'r') as f_in:
                for line in f_in:
                    if line.startswith('#'):
                        current_f.write(line)
                        continue
                    
                    has_non_comment_record = True
                    
                    # Check for boundary (a primary transcript line)
                    is_boundary = any(feat in line for feat in primary_features)
                    if is_boundary:
                        has_primary_feature = True
                    
                    # If we've reached the target chunk size, we only split AT a boundary
                    # so we don't sever a transcript from its downstream exons
                    if current_chunk_bytes >= target_chunk_bytes and is_boundary:
                        current_f.close()
                        chunk_index += 1
                        current_chunk_bytes = 0
                        
                        d = os.path.join(SPLIT_ROOT_DIR, str(chunk_index))
                        os.makedirs(d, exist_ok=True)
                        current_f = open(os.path.join(d, os.path.basename(args.isoforms) + '.split' + str(chunk_index)), 'w')
                        split_outs.append((os.path.abspath(d), current_f.name))

                    current_f.write(line)
                    current_chunk_bytes += len(line.encode('utf-8'))
        finally:
            if not current_f.closed:
                current_f.close()
        
        if not has_non_comment_record:
            qc_logger.error(f"Input file '{args.isoforms}' contains only comments or is empty.")
            raise ValueError(f"Input file '{args.isoforms}' contains only comments or is empty.")
            
        if not has_primary_feature:
            qc_logger.warning(f"No primary features (e.g., transcript, mRNA) detected in '{args.isoforms}'. SQANTI3 might fail to process this file correctly.")

    elif args.fasta:
        split_outs = split_fasta_input(args.isoforms, SPLIT_ROOT_DIR, args.chunks)
        # Align all the sequences at once, as a run without chunks does: an aligner per chunk builds its
        # own genome index, and they all run at the same time. Each chunk gets the alignments of its
        # sequences as its own SAM, so it skips the alignment. The whole SAM is removed with SPLIT_ROOT_DIR
        _, all_sam, _, _, _ = get_corr_filenames(SPLIT_ROOT_DIR, args.output)
        renamed_isoforms = align_isoforms(SPLIT_ROOT_DIR, all_sam, args.cpus, args.refFasta,
                                          args.isoforms, args.aligner_choice,
                                          args.gmap_index, args.refGTF,
                                          args.minimap2_preset, args.minimap2_args,
                                          args.minimap2_index)
        # Chunk of every cleaned up isoform ID: the chunks and the renamed file keep the input order
        chunk_sizes = []
        for _, chunk_file in split_outs:
            with open(chunk_file) as h:
                chunk_sizes.append(sum(line.startswith('>') for line in h))
        chunk_of_isoform = {}
        # The renamed file is a FASTQ when it keeps the base qualities
        isoform_ids = (title for title, _ in read_fasta_fastq(renamed_isoforms))
        for i, size in enumerate(chunk_sizes):
            for _ in range(size):
                chunk_of_isoform[next(isoform_ids)] = i
        # Every chunk gets the SAM header and the alignments of its isoforms
        split_sams = [open(get_corr_filenames(d, args.output)[1], 'w') for d, _ in split_outs]
        with open(all_sam) as h:
            for line in h:
                if line.startswith('@'):
                    for f in split_sams:
                        f.write(line)
                else:
                    split_sams[chunk_of_isoform[line.split('\t', 1)[0]]].write(line)
        for f in split_sams:
            f.close()

    else:
        split_outs = split_aligned_input(args, SPLIT_ROOT_DIR, genome_dict)

    # -t is the CPU budget of the whole run, and only the CPUs this process
    # may use count, such as a SLURM allocation, not every CPU of the machine
    max_workers, chunk_cpus = chunk_cpu_plan(args.cpus, len(split_outs), available_cpu_count())
    qc_logger.info(f"Running up to {max_workers} chunks at the same time with {chunk_cpus} CPUs each")

    workers = []
    for i, (d, x) in enumerate(split_outs):
        args2 = copy.deepcopy(args)
        args2.isoforms = x
        args2.novel_gene_prefix = str(i)
        args2.dir = d
        args2.report = 'skip'
        args2.cpus = chunk_cpus
        workers.append((f"chunk {x}", run, (args2, genome_dict, reference)))
    run_workers(workers, max_workers, shared_inputs=genome_dict is not None)
    return [d for (d,x) in split_outs]

def concat_tables(in_files, out_file):
    """
    Concatenate tab-separated files that share a one-line header, keeping the header once.
    Missing input files are skipped. out_file is only written if at least one input exists.

    :return: number of data lines written
    """
    in_files = [f for f in in_files if os.path.exists(f)]
    if not in_files:
        return 0
    n_lines = 0
    with open(out_file, 'w') as out:
        for i, in_file in enumerate(in_files):
            with open(in_file) as h:
                header = h.readline()
                if i == 0:
                    out.write(header)
                for line in h:
                    out.write(line)
                    n_lines += 1
    return n_lines

def concat_sams(in_files, out_file):
    """
    Concatenate the SAM files of the chunks. The header (@ lines) is taken from the first chunk:
    all chunks are aligned to the same genome, so their @SQ lines are identical.
    """
    with open(out_file, 'w') as out:
        for i, in_file in enumerate(in_files):
            with open(in_file) as h:
                for line in h:
                    if line.startswith('@') and i > 0:
                        continue
                    out.write(line)

def combine_alignment_outputs(args, split_dirs):
    """
    Combine the outputs of the alignment step of each chunk (only produced with FASTA/FASTQ or BAM/SAM input):
    corrected alignments (as a sorted, indexed BAM), indels table, supplementary alignments report and
    unmapped isoforms list. Without this, they are lost when the split directories are removed.
    """
    _, corrSAM, _, _, _ = get_corr_filenames(args.dir, args.output)
    split_sams = [get_corr_filenames(d, args.output)[1] for d in split_dirs]
    if not all(os.path.exists(sam) for sam in split_sams):
        qc_logger.warning("Not all chunks have an alignment SAM file. The corrected SAM will not be combined.")
        return

    concat_sams(split_sams, corrSAM)

    def indels_name(sam):
        # Same naming as calc_indels_from_sam: <corrected SAM without extension>_indels.txt
        return os.path.splitext(sam)[0] + "_indels.txt"
    concat_tables([indels_name(sam) for sam in split_sams], indels_name(corrSAM))
    sort_and_index_alignment(corrSAM, get_corr_bam_name(args.dir, args.output), args.cpus)

    # Same warnings as a run without chunks, now with the final paths (the chunks only log a debug line)
    supplementary_file = get_supplementary_name(args.dir, args.output)
    n_split = 0
    if concat_tables([get_supplementary_name(d, args.output) for d in split_dirs], supplementary_file) > 0:
        with open(supplementary_file) as h:
            n_split = len({line.split('\t')[0] for line in h} - {"isoform"})
    warn_supplementary(n_split, supplementary_file)

    unmapped_file = get_unmapped_name(args.dir, args.output)
    n_unmapped = concat_tables([get_unmapped_name(d, args.output) for d in split_dirs], unmapped_file)
    warn_unmapped(n_unmapped, unmapped_file)

def combine_split_runs(args, split_dirs, genome_dict=None):
    """
    Combine .faa, .fasta, .gtf, .classification.txt, .junctions.txt and, with FASTA/FASTQ or BAM/SAM input,
    the alignment outputs (.bam, indels, supplementary alignments, unmapped isoforms).
    Then write out the PDF report
    """
    corrGTF, _, corrFASTA, corrORF , corrCDS_GTF_GFF = get_corr_filenames(args.dir, args.output)
    outputClassPath, outputJuncPath = get_class_junc_filenames(args.dir,args.output)

    if args.isoform_hits:
        isoform_hits = open(get_isoform_hits_name(args.dir, args.output)+'_tmp', 'w')
    if args.include_ORF:
        f_faa = open(corrORF, 'w')
    f_fasta = open(corrFASTA, 'w')
    f_gtf = open(corrGTF, 'w')
    f_junc_temp = open(outputJuncPath+"_tmp", "w")

    isoforms_info = {}
    headers = []
    for i,split_d in enumerate(split_dirs):
        _gtf, _, _fasta, _orf , _ = get_corr_filenames(split_d,args.output)
        _, _junc = get_class_junc_filenames(split_d,args.output)
        _info = get_pickle_filename(split_d,args.output)
        if args.include_ORF:
            with open(_orf) as h: f_faa.write(h.read())
        with open(_gtf) as h: f_gtf.write(h.read())
        with open(_fasta) as h: f_fasta.write(h.read())
        with open(f"{_junc}_tmp") as h:
            if i == 0:
                f_junc_temp.write(h.readline())
            else:
                h.readline()
            f_junc_temp.write(h.read())

        if args.isoform_hits:
            _iso_hits = f"{get_isoform_hits_name(split_d, args.output)}_tmp"
            with open(_iso_hits) as h:
                if i == 0:
                    isoform_hits.write(h.readline())
                else: # skip the header line
                    h.readline()
                isoform_hits.write(h.read())
        # Retrieving the isoform object and the junctions header
        with open(_info, 'rb') as h:
            isoforms_info.update(pickle.load(h))
            headers.append(pickle.load(h))
        if args.include_ORF:
            src_dir = os.path.join(split_d, "TD2")
            dst_dir = os.path.join(args.dir, "TD2", f"TD2_{i}")
            # If the directory is not removed, further runs will create nested directories if moving directly
            if os.path.exists(dst_dir):
                shutil.rmtree(dst_dir)

            # Now move the directory.
            shutil.move(src_dir, dst_dir)
    f_fasta.close()
    f_gtf.close()
    f_junc_temp.close()

    if args.fasta or args.aligned:
        combine_alignment_outputs(args, split_dirs)

    # Fix novel genes and classify FSM
    isoforms_info = rename_novel_genes(isoforms_info, args.novel_gene_prefix)
    isoforms_info = classify_fsm(isoforms_info)
    
    # Process expression data natively across all processed chunks
    isoforms_info = isoform_expression_info(isoforms_info, args.expression, args.short_reads, args.dir, corrFASTA, args.cpus)
    ## FL count file
    if args.fl_count:
        isoforms_info = full_length_quantification(args.fl_count, isoforms_info, args.counts_design,
                                                   args.min_expression)
    isoforms_info,RTS_info = process_rts(isoforms_info,outputJuncPath,args.refFasta,genome_dict)

    fields_junc_cur = headers[0]
    if args.include_ORF:
        write_collapsed_GFF_with_CDS(isoforms_info, corrGTF, corrCDS_GTF_GFF)
    write_classification_output(isoforms_info, outputClassPath)
    write_junction_output(outputJuncPath, RTS_info, fields_junc_cur)
    #write omitted isoforms if requested minimum reference length is more than 0
    isoforms_info = write_omitted_isoforms(isoforms_info, args.dir, args.output,
                                            args.min_ref_len, args.is_fusion)
    #isoform hits to file if requested
    if args.isoform_hits:
        write_isoform_hits(args.dir, args.output, isoforms_info)
        isoform_hits.close()

    if args.include_ORF:
        f_faa.close()
    cleanup(outputClassPath, outputJuncPath)

    if args.report != 'skip':
        generate_report(args.saturation,args.report, outputClassPath, outputJuncPath)

# Run TUSCO benchmarking report if requested
    if hasattr(args, 'tusco') and args.tusco:
        # Pass both sample GTF (corrected) and reference GTF for IGV-like plots
        generate_tusco_report(args.tusco, outputClassPath, corrGTF, args.refGTF)
