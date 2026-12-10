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


from src.qc_pipeline import finalize_isoforms, run
from src.parsers import read_genome, reference_by_chromosome
from src.helpers import (
    align_isoforms, alignment_sam_lines, AlignmentGenomeCheck, without_sequence, get_corr_filenames, get_class_junc_filenames, get_isoform_hits_name, get_pickle_filename, 
    get_supplementary_name, get_unmapped_name, get_alignment_summary_name, combine_alignment_summaries, get_corr_bam_name, needs_corrected_fasta, needs_corrected_gtf, sort_and_index_alignment, is_alignment_file, is_fastq_file, read_fasta_fastq, uncompressed_size, warn_supplementary, warn_unmapped)
from src.qc_output import cleanup, generate_report, generate_tusco_report
from src.commands import killed_by_sigkill
from src.module_logging import qc_logger

# TODO: Create a special logging for the parallelization, to handle the individual logs of the splits into  their own files

# transcript_id attribute of a GTF line
GTF_TRANSCRIPT_ID = re.compile(r'transcript_id "([^"]+)"')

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
    split_root_dir. The input is read once through samtools and checked against the genome as it is
    split, without writing it whole first (a SAM of the whole run already in split_root_dir is split
    instead, as a previous run left it). Each chunk gets the header and all the records of its
    isoforms as its own corrected SAM, so the chunk uses it instead of aligning. An isoform goes to
    the chunk given by a hash of its name: its records (primary, secondary, supplementary) need not
    be adjacent, as in a BAM sorted by position, and no table of all the names is kept in memory.
    Without args.alignment_outputs the mapped records are written without sequences and qualities.
    Chunks that get no records are not run.

    :param args: QC arguments (isoforms, output, chunks, cpus, refFasta, strand_source, alignment_outputs)
    :param split_root_dir: directory for the chunks
    :param genome_dict: genome read by read_shared_inputs, or None to read the lengths from refFasta
    :return: list of (chunk directory, chunk SAM file)
    :raises ValueError: if the input has no alignment records
    :raises SystemExit: if the alignment was not made against the reference genome
    """
    if genome_dict is None:
        genome_lengths = {name: len(record) for name, record in read_genome(args.refFasta, args.dir).items()}
    else:
        genome_lengths = {name: len(record) for name, record in genome_dict.items()}
    keep_sequences = getattr(args, 'alignment_outputs', True)
    _, all_sam, _, _, _ = get_corr_filenames(split_root_dir, args.output)
    check = None
    if os.path.exists(all_sam):
        qc_logger.info(f"Aligned SAM {all_sam} already exists. Using it...")
        lines = open(all_sam)
    else:
        qc_logger.info(f"Using the alignments of {args.isoforms} instead of aligning the isoforms")
        check = AlignmentGenomeCheck(genome_lengths, args.strand_source)
        lines = alignment_sam_lines(args.isoforms, args.cpus,
                                            os.path.join(split_root_dir, "logs", "samtools_view.log"))

    chunk_outs = []
    for i in range(args.chunks):
        chunk_dir = os.path.abspath(os.path.join(split_root_dir, str(i)))
        os.makedirs(chunk_dir, exist_ok=True)
        chunk_outs.append((chunk_dir, get_corr_filenames(chunk_dir, args.output)[1]))
    n_records = [0] * args.chunks
    split_sams = [open(chunk_sam, 'w') for _, chunk_sam in chunk_outs]
    for line in lines:
        if check is not None:
            check.add(line)
        if not keep_sequences:
            line = without_sequence(line)
        if line.startswith('@'):
            for f in split_sams:
                f.write(line)
        else:
            i = zlib.crc32(line.split('\t', 1)[0].encode()) % args.chunks
            split_sams[i].write(line)
            n_records[i] += 1
    for f in split_sams:
        f.close()
    if check is None:
        lines.close()
    else:
        check.finish([chunk_sam for _, chunk_sam in chunk_outs], args.isoforms)

    split_outs = [out for out, n in zip(chunk_outs, n_records) if n > 0]
    if not split_outs:
        qc_logger.error(f"Input file '{args.isoforms}' contains no alignments.")
        raise ValueError(f"Input file '{args.isoforms}' contains no alignments.")

    return split_outs

# Memory in use, as a percentage of the limit, above which no new worker starts
MAX_MEMORY_PERCENT = 85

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

class WorkerKilledError(RuntimeError):
    """A worker of run_workers was killed by SIGKILL, most likely for lack of memory."""


def memory_budget():
    """
    Bytes of memory that the workers of a run may still use: MAX_MEMORY_PERCENT of the limit
    (that of the job's cgroup when there is one, or else the memory of the machine) minus the
    memory in use when it is called.

    :return: bytes, at least 0
    """
    cgroup_memory = read_cgroup_memory()
    if cgroup_memory is None:
        machine = psutil.virtual_memory()
        used, limit = machine.total - machine.available, machine.total
    else:
        used, limit = cgroup_memory
    result = max(0, limit * MAX_MEMORY_PERCENT // 100 - used)

    return result

def run_workers(workers, max_workers, shared_inputs, worker_memory=None):
    """
    Run each worker in its own process, at most max_workers at the same time,
    starting a new one only while the memory in use, against the job's limit
    when there is one, stays below 85 % (or when none is running).

    The memory in use only shows what the running workers have taken so far, not what they will
    take. With worker_memory, a worker also starts only if the estimated peaks of the running
    workers plus its own fit in the memory that was free when the run began (memory_budget), or
    if none is running; the first pending worker that fits starts.

    :param workers: list of (label, function, arguments) to run as function(*arguments)
    :param max_workers: number of workers that may run at the same time (at least 1)
    :param shared_inputs: whether the workers share inputs already read by this
                          process (forked workers); otherwise each reads its own
                          and the launches are spaced to let memory settle
    :param worker_memory: estimated peak memory of each worker in bytes, in the order of
                          workers, or None to start them by the memory in use only
    :raises WorkerKilledError: if any worker was killed by SIGKILL, which the kernel sends when
        the job runs out of memory (exit code -9, or 137 from a worker that passes it on)
    :raises RuntimeError: if any other worker ends with a non-zero exit code. The message gives
        the exit code of each failed worker
    """
    needs = [0] * len(workers) if worker_memory is None else list(worker_memory)
    budget = None if worker_memory is None else memory_budget()
    pending = [(worker, need) for worker, need in zip(workers, needs)]
    active = []
    launched = []
    while pending or active:
        active = [(label, p, need) for label, p, need in active if p.is_alive()]
        mem_percent = memory_use_percent()
        can_launch_mem = mem_percent < MAX_MEMORY_PERCENT or len(active) == 0
        # First pending worker whose estimated peak fits next to those of the running ones
        reserved = sum(need for _, _, need in active)
        fits = [i for i, (_, need) in enumerate(pending)
                if budget is None or not active or reserved + need <= budget]
        if fits and len(active) < max_workers and can_launch_mem:
            (label, target, target_args), need = pending.pop(fits[0])
            estimate = "" if budget is None else f", estimated peak {need / 1e9:.1f} GB"
            qc_logger.info(f"Launching worker on {label} (Active workers: {len(active)+1}, "
                           f"Mem usage: {mem_percent}%{estimate})")
            p = Process(target=target, args=target_args)
            p.start()
            active.append((label, p, need))
            launched.append((label, p))
            # Brief pause to let memory initialize before spawning another worker.
            # Only a worker that reads its own genome and reference needs it
            if not shared_inputs:
                time.sleep(2)
        else:
            # Wait for resources to free up: until a worker ends, checking
            # again at least every second
            wait([p.sentinel for _, p, _ in active], timeout=1)
    failed = []
    killed = False
    for label, p in launched:
        p.join()
        if p.exitcode != 0:
            failed.append(f"{label} (exit code {p.exitcode})")
            killed = killed or killed_by_sigkill(p.exitcode)
    if killed:
        raise WorkerKilledError(f"These runs failed: {', '.join(failed)}. See their logs. A worker "
                                f"was killed by SIGKILL, most likely for lack of memory.")
    if failed:
        raise RuntimeError(f"These runs failed: {', '.join(failed)}. See their logs.")

def read_shared_inputs(args):
    """
    Read the genome and parse the reference annotation once for all the chunks.
    Forked workers share them with this process instead of reading them again
    (the reference is shared as its cache, read by each worker one chromosome
    at a time).
    With another start method they would be pickled for every worker, so None
    is returned and each worker reads its own, as before.
    """
    genome_dict, reference = None, None
    if get_start_method() == 'fork':
        genome_dict = read_genome(args.refFasta, args.dir)
        # The genePred written by reference_parser is only needed while parsing
        with tempfile.TemporaryDirectory(dir=args.dir) as ref_dir:
            os.makedirs(os.path.join(ref_dir, 'logs'))
            reference = reference_by_chromosome(args.refGTF, ref_dir, args.output,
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
        chunk_files = [current_f]
        # Chunk of each transcript_id, set by its first line: some tools (e.g. Bambu) write the
        # exons of a transcript after lines of other transcripts, and a chunk boundary between
        # them would split the transcript into two partial isoforms with the same ID
        transcript_chunks = {}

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
                    transcript_match = GTF_TRANSCRIPT_ID.search(line)
                    seen_chunk = (None if transcript_match is None
                                  else transcript_chunks.get(transcript_match.group(1)))

                    # If we've reached the target chunk size, we only split AT a boundary
                    # so we don't sever a transcript from its downstream exons
                    if current_chunk_bytes >= target_chunk_bytes and is_boundary and seen_chunk is None:
                        current_f.close()
                        chunk_index += 1
                        current_chunk_bytes = 0

                        d = os.path.join(SPLIT_ROOT_DIR, str(chunk_index))
                        os.makedirs(d, exist_ok=True)
                        current_f = open(os.path.join(d, os.path.basename(args.isoforms) + '.split' + str(chunk_index)), 'w')
                        split_outs.append((os.path.abspath(d), current_f.name))
                        chunk_files.append(current_f)

                    if seen_chunk is None or seen_chunk == chunk_index:
                        current_f.write(line)
                        current_chunk_bytes += len(line.encode('utf-8'))
                        if transcript_match is not None:
                            transcript_chunks[transcript_match.group(1)] = chunk_index
                    else:
                        # A later line of a transcript that started in an earlier chunk
                        earlier_f = chunk_files[seen_chunk]
                        if earlier_f.closed:
                            earlier_f = open(earlier_f.name, 'a')
                            chunk_files[seen_chunk] = earlier_f
                        earlier_f.write(line)
        finally:
            for chunk_f in chunk_files:
                if not chunk_f.closed:
                    chunk_f.close()
        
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

def concat_tables(in_files, out_file, remove_inputs=False):
    """
    Concatenate tab-separated files that share a one-line header, keeping the header once.
    Missing input files are skipped. out_file is only written if at least one input exists.
    With remove_inputs, each input is removed once copied.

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
            if remove_inputs:
                os.remove(in_file)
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
    Without args.alignment_outputs the chunks keep no alignments or indels table, so only the
    reports are combined.
    """
    _, corrSAM, _, _, _ = get_corr_filenames(args.dir, args.output)
    split_sams = [get_corr_filenames(d, args.output)[1] for d in split_dirs]
    if args.alignment_outputs:
        if not all(os.path.exists(sam) for sam in split_sams):
            qc_logger.warning("Not all chunks have an alignment SAM file. The corrected SAM will not be combined.")
            return
        concat_sams(split_sams, corrSAM)

        def indels_name(sam):
            # Same naming as calc_indels_from_sam: <corrected SAM without extension>_indels.txt
            return os.path.splitext(sam)[0] + "_indels.txt"
        concat_tables([indels_name(sam) for sam in split_sams], indels_name(corrSAM))
        sort_and_index_alignment(corrSAM, get_corr_bam_name(args.dir, args.output), args.cpus)

    # Same warnings as a run without chunks, now with the final paths (the chunks only log a debug line).
    # The reports of the chunks are removed once combined (they are as large as the combined ones).
    supplementary_file = get_supplementary_name(args.dir, args.output)
    n_split = 0
    if concat_tables([get_supplementary_name(d, args.output) for d in split_dirs], supplementary_file,
                     remove_inputs=True) > 0:
        with open(supplementary_file) as h:
            n_split = len({line.split('\t')[0] for line in h} - {"isoform"})
    warn_supplementary(n_split, supplementary_file)

    unmapped_file = get_unmapped_name(args.dir, args.output)
    n_unmapped = concat_tables([get_unmapped_name(d, args.output) for d in split_dirs], unmapped_file,
                               remove_inputs=True)
    warn_unmapped(n_unmapped, unmapped_file)

    if getattr(args, 'alignment_summary', False):
        combine_alignment_summaries([get_alignment_summary_name(d, args.output) for d in split_dirs],
                                    get_alignment_summary_name(args.dir, args.output))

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
    # With --classification_only, the chunks write no junction table and, unless Kallisto
    # needs it, no corrected FASTA
    write_fasta = needs_corrected_fasta(args)
    if write_fasta:
        f_fasta = open(corrFASTA, 'w')
    # SQANTI-reads reads no corrected GTF: each chunk then removed its GTF (as large as the
    # junction table on millions of reads) once its genePred was made
    write_gtf = needs_corrected_gtf(args)
    if write_gtf:
        f_gtf = open(corrGTF, 'w')
    # The junction tables of the chunks are read in place, as one table, and removed once
    # the final table is written: not copied into one more table first
    junction_files = []

    # Files of the isoforms classified by each chunk, read one chromosome at a time
    spilled_groups = []
    n_isoforms = 0
    headers = []
    for i,split_d in enumerate(split_dirs):
        _gtf, _, _fasta, _orf , _ = get_corr_filenames(split_d,args.output)
        _, _junc = get_class_junc_filenames(split_d,args.output)
        _info = get_pickle_filename(split_d,args.output)
        # The files of the chunks are copied a block at a time, not read whole into memory, and
        # removed once copied, so that the disk does not hold two copies of them
        if args.include_ORF:
            with open(_orf) as h: shutil.copyfileobj(h, f_faa)
        if write_gtf:
            with open(_gtf) as h: shutil.copyfileobj(h, f_gtf)
            os.remove(_gtf)
        if write_fasta:
            with open(_fasta) as h: shutil.copyfileobj(h, f_fasta)
            os.remove(_fasta)
        if not args.classification_only:
            junction_files.append(f"{_junc}_tmp")

        if args.isoform_hits:
            _iso_hits = f"{get_isoform_hits_name(split_d, args.output)}_tmp"
            with open(_iso_hits) as h:
                if i == 0:
                    isoform_hits.write(h.readline())
                else: # skip the header line
                    h.readline()
                isoform_hits.write(h.read())
        # Retrieving where the chunk wrote its isoforms and the junctions header
        with open(_info, 'rb') as h:
            spilled = pickle.load(h)
            headers.append(pickle.load(h))
        spilled_groups.append(spilled['groups'])
        n_isoforms += spilled['n_isoforms']
        if args.include_ORF:
            src_dir = os.path.join(split_d, "TD2")
            dst_dir = os.path.join(args.dir, "TD2", f"TD2_{i}")
            # If the directory is not removed, further runs will create nested directories if moving directly
            if os.path.exists(dst_dir):
                shutil.rmtree(dst_dir)

            # Now move the directory.
            shutil.move(src_dir, dst_dir)
    if write_fasta:
        f_fasta.close()
    if write_gtf:
        f_gtf.close()
    # Close the combined hits so that write_isoform_hits reads all of them
    if args.isoform_hits:
        isoform_hits.close()

    if args.fasta or args.aligned:
        combine_alignment_outputs(args, split_dirs)

    # Fix novel genes, classify FSM, expression, FL counts and RT switching across all the
    # chunks, and write the outputs (the rows of each chromosome are in several chunks, so
    # the RT-switching junctions are found again from the combined junction table)
    fields_junc_cur = headers[0]
    finalize_isoforms(args, spilled_groups, n_isoforms, None, fields_junc_cur, genome_dict,
                      corrGTF, corrFASTA, corrCDS_GTF_GFF, outputClassPath, outputJuncPath,
                      junction_files)

    if args.include_ORF:
        f_faa.close()
    cleanup(outputClassPath, outputJuncPath)

    if args.report != 'skip':
        generate_report(args.saturation,args.report, outputClassPath, outputJuncPath, args.cpus)

# Run TUSCO benchmarking report if requested
    if hasattr(args, 'tusco') and args.tusco:
        # Pass both sample GTF (corrected) and reference GTF for IGV-like plots
        generate_tusco_report(args.tusco, outputClassPath, corrGTF, args.refGTF)
