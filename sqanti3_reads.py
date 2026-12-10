#!/usr/bin/env python
import argparse
import subprocess, os, sys, fnmatch, shutil
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pa_csv
import pyarrow.parquet as pq
import pandas as pd
import hashlib
import pysam
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

# SQANTI_Reads: Structural and Quality Annotation of Novel Transcripts in reads
# Author: Carolina Monzo

from src.reads_argparse import reads_argparser
from src.module_logging import reads_logger, update_logger
from src.commands import KILLED_EXIT_CODE, minimap2_index_command, split_minimap2_args
from src.helpers import has_reference_sequences
from src.qc_output import write_table_parquet
from src.parallel import (WorkerKilledError, available_cpu_count, chunk_cpu_plan, memory_budget,
                          read_shared_inputs, run_workers)
import logging

__author__  = "carolina.monzo@csic.es"
__version__ = '1.0'  # Python 3.7

# Streaming awk that emits each multi-exon read's unique junction chain (UJC) straight from
# the junction table of SQANTI3-QC, which has one row per intron of every read, in the order
# of its exons, under its 1-based coordinates (genomic_start_coord = previous exon end + 1,
# genomic_end_coord = next exon start - 1). The chain
#   chr<chrom>_<strand>_<i1start>_<i1end>_<i2start>_<i2end>...
# is the one that was built from the exons of the corrected GTF (same reads, byte-identical
# lines), so the 9 GB GTF of a sample of millions of reads is no longer kept for this, and
# the table is half the work to read. Columns are found by name in the header; the rows of
# a read are consecutive; monoexons have no row and produce no line (jxn_string stays NaN,
# keyed separately).
_UJC_AWK = r'''BEGIN { FS = "\t" }
{ sub(/\r$/, "") }
NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
$0 == "" { next }
{
  tid = $col["isoform"]
  if (tid != cur) {
    if (cur != "") print cur "\t" chain
    cur = tid; c = $col["chrom"]; sub(/^chr/, "", c)
    chain = "chr" c "_" $col["strand"]
  }
  chain = chain "_" $col["genomic_start_coord"] "_" $col["genomic_end_coord"]
}
END { if (cur != "") print cur "\t" chain }'''


utilitiesPath = os.path.join(os.path.dirname(os.path.realpath(__file__)), "src/utilities")
sys.path.insert(0, utilitiesPath)
sqantiqcPath = os.path.join(os.path.dirname(os.path.realpath(__file__)))

# Extensions of the read files of a sample: FASTQ, plain or gzipped
FASTQ_EXTENSIONS = (".fastq", ".fastq.gz", ".fq", ".fq.gz")
# Structural categories that SQANTI3-QC names novelGene_N, one name per read, and that
# SQANTI-reads groups into novel genes by exon overlap across the samples
NOVEL_GENE_CATEGORIES = ("intergenic", "genic_intron")
# Estimated peak memory, in bytes, of the SQANTI3-QC of a sample: a fixed part, a part per
# chunk (each chunk is a process with its share of the reference) and a part per read (BAM
# record), measured with ONT reads against GRCh38 and GENCODE v39 (1.7, 3.5 and 28.8 M
# records: 1.66, 2.39 and 15.7 GB with 4 chunks; the per-read part grows with the sample,
# so it is set by the largest one)
QC_MEMORY_FIXED = 400_000_000
QC_MEMORY_PER_CHUNK = 150_000_000
QC_MEMORY_PER_READ = 520
# Bytes of an input file per read, to estimate its reads when a BAM file has no index
# (FASTQ files are taken as uncompressed; gzipped ones give fewer reads than they have)
INPUT_BYTES_PER_READ = {".bam": 1_000, ".sam": 3_000, ".gtf": 500, ".gff": 500}
INPUT_BYTES_PER_READ_DEFAULT = 2_000
# Estimated peak memory of the UJC step and of the tables of a sample: a fixed part plus a
# part per byte of its classification file (same runs: UJC step 0.5, 0.9 and 7.4 GB, tables
# 2.3, 3.9 and 17.8 GB, for classifications of 0.42, 0.84 and 5.4 GB)
TABLES_MEMORY_FIXED = 200_000_000
UJC_MEMORY_PER_BYTE = 1.4
TABLES_MEMORY_PER_BYTE = 3.5
# Bytes of a text table parsed and converted to pandas at a time by _read_text_columns
TEXT_READ_BLOCK_SIZE = 1 << 20
# Values that pd.read_csv reads as missing by default (pandas STR_NA_VALUES)
PANDAS_NA_VALUES = ['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND',
                    '1.#QNAN', '<NA>', 'N/A', 'NA', 'NULL', 'NaN', 'None', 'n/a', 'nan', 'null']
# Bytes of text per row of a classification written in Parquet, to estimate memory from its
# rows as from the size of its text (D5_2: 5.36 GB of text for 17.8 M reads)
CLASSIFICATION_TEXT_BYTES_PER_ROW = 300
# Rows of a junction table in Parquet read at a time to build the junction chains
UJC_PARQUET_BATCH_ROWS = 1 << 20


def existing_table(txt_path: str) -> str:
    """Path of a table of SQANTI3-QC or SQANTI-reads as it is on disk: the text table, or else
    the Parquet table of the same name, written with --parquet.

    :param txt_path: path of the table with its .txt extension
    :return: txt_path if it exists, else its .parquet path if that exists, else txt_path
    """
    result = txt_path
    parquet_path = os.path.splitext(txt_path)[0] + ".parquet"
    if not os.path.exists(txt_path) and os.path.exists(parquet_path):
        result = parquet_path

    return result


def _run_parallel(func, items, jobs):
    """Run func(item) over items, in parallel with a thread pool when jobs>1.

    A thread pool is used (not processes) because the per-sample work is
    dominated by external subprocesses / file I/O, which release the GIL — so
    this gives real parallelism without pickling. Exceptions propagate.
    """
    jobs = max(1, int(jobs or 1))
    items = list(items)
    if jobs <= 1 or len(items) <= 1:
        for it in items:
            func(it)
        return
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=min(jobs, len(items))) as ex:
        # list() forces evaluation so any worker exception is re-raised here.
        list(ex.map(func, items))

def _missing_qc_outputs(args, sample_id: str, file_acc: str) -> list[str]:
    """Names of the SQANTI3-QC outputs of a sample that are not in --sqanti_dirs.

    The UJC step reads the classification and the junctions of the sample, and the tables
    read its junctions too; with --skip_hash, the reads classification already carries the
    hashes. Each table may be text or Parquet.

    :param args: SQANTI-reads arguments (sqanti_dirs and SKIPHASH)
    :param sample_id: sampleID of the sample, the prefix of its files
    :param file_acc: file_acc of the sample, its folder in --sqanti_dirs
    :return: names of the missing files, empty when the sample can be gathered from there
    """
    if getattr(args, "SKIPHASH", False):
        suffixes = ("_reads_classification.txt", "_junctions.txt")
    else:
        suffixes = ("_classification.txt", "_junctions.txt")
    sample_dir = os.path.join(args.sqanti_dirs, str(file_acc))
    result = [f"{sample_id}{suffix}" for suffix in suffixes
              if not os.path.isfile(existing_table(os.path.join(sample_dir,
                                                                f"{sample_id}{suffix}")))]

    return result

def check_sqanti_dirs(args, df: pd.DataFrame) -> pd.Series:
    """Tell which samples are gathered from --sqanti_dirs, before any sample is processed.

    A sample without its SQANTI3-QC outputs there has its QC run, as in simple mode, when its
    reads are in --raw_data_dir and --refFasta is given; not with --skip_hash, which reads the
    hashed classification from --sqanti_dirs. All the other such samples are reported in one
    error, so that a run with many samples does not fail on them one at a time.

    :param args: SQANTI-reads arguments
    :param df: design table, with the sampleID and file_acc columns
    :return: boolean Series aligned with df, True for the samples gathered from --sqanti_dirs
    :raises SystemExit: if any sample has neither its QC outputs nor reads to run its QC
    """
    design_accs = df['file_acc'].astype(str).tolist()
    can_run_qc = (not getattr(args, "SKIPHASH", False) and bool(args.refFasta)
                  and os.path.isfile(args.refFasta))
    gathered = []
    problems = []
    for sample_id, file_acc in zip(df['sampleID'], design_accs):
        missing = _missing_qc_outputs(args, sample_id, file_acc)
        reads_file = None
        if missing and can_run_qc:
            # Same order of preference as get_method_runSQANTI3
            reads_file = (_find_sample_file(args.input_dir, file_acc, ".g*f", design_accs)
                          or _find_sample_file(args.input_dir, file_acc, ".[bs]am", design_accs)
                          or _find_sample_file(args.input_dir, file_acc, FASTQ_EXTENSIONS,
                                               design_accs))
        if missing and reads_file is not None:
            reads_logger.info(f"Sample {sample_id}: {', '.join(missing)} not in "
                              f"{os.path.join(args.sqanti_dirs, file_acc)}, so its SQANTI3-QC "
                              f"is run from {reads_file}")
        elif missing:
            problems.append(f"  {sample_id} (folder {file_acc}): {', '.join(missing)}")
        gathered.append(not missing)
    if problems:
        reads_logger.error(
            f"ERROR: SQANTI3-QC outputs missing in --sqanti_dirs {args.sqanti_dirs} (one folder "
            f"per file_acc, files prefixed with the sampleID, as .txt or .parquet):\n"
            + "\n".join(problems)
            + "\nRun the QC of these samples first (e.g. sqanti3_reads.py --qc_only), or put "
            "their reads in --raw_data_dir and give --refFasta (not possible with --skip_hash)")
        sys.exit(-1)
    result = pd.Series(gathered, index=df.index)

    return result

def fill_design_table(args):
    df = pd.read_csv(args.inDESIGN, sep = ",")
    # If number of columns is less than 2, probably wrongly formatted
    if df.shape[1] < 2:
        reads_logger.error(f"ERROR: {args.inDESIGN} is incorrectly formatted, is it not separated by commas?")
        sys.exit(-1)
    if args.sqanti_dirs:
        gathered = check_sqanti_dirs(args, df)

    # Create the new columns
    # We always overwrite these columns to ensure they match the current run arguments
    # regardless of what might be in the input CSV (which could have stale paths).
    
    # Classification file: normally the (jxnHash-augmented) file that the UJC
    # hashing step writes into OUTPUT. With --skip_hash that step is not run, so
    # the file is never created in OUTPUT; read the already-hashed classification
    # straight from the existing SQANTI3 dirs instead (otherwise the run fails
    # looking for a file that was never created).
    if getattr(args, "SKIPHASH", False) and args.sqanti_dirs:
        df['classification_file'] = args.sqanti_dirs + '/' + df['file_acc'] + '/' + df['sampleID'] + '_reads_classification.txt'
    else:
        df['classification_file'] = args.OUTPUT + '/' + df['file_acc'] + '/' + df['sampleID'] + '_reads_classification.txt'
    
    # Junction file is the INPUT file we need to read
    # It is in sqanti_dirs for the samples gathered from there (fast mode), and in OUTPUT for
    # those whose QC this run makes (simple mode, or a sample missing from sqanti_dirs).
    if args.sqanti_dirs:
         gathered_files = args.sqanti_dirs + '/' + df['file_acc'] + '/' + df['sampleID'] + '_junctions.txt'
         output_files = args.OUTPUT + '/' + df['file_acc'] + '/' + df['sampleID'] + '_junctions.txt'
         df['junction_file'] = gathered_files.where(gathered, output_files)
    else:
         # If no sqanti_dirs provided, we assume we are generating it in OUTPUT
         df['junction_file'] = args.OUTPUT + '/' + df['file_acc'] + '/' + df['sampleID'] + '_junctions.txt'
        
    return(df)

def sample_cpu_plan(cpus: int, n_samples: int, jobs: int | str, chunks: int | str,
                    available_cpus: int) -> tuple[int, int, int]:
    """Share the CPUs of the run among the samples whose SQANTI3-QC runs at the same time.

    -t is the CPU budget of the whole run, limited to the CPUs this process may use. As many
    samples as CPUs run at once (at most --jobs), each with an equal share of the budget, and
    with --chunks auto each sample is split in as many chunks as CPUs it gets, so that the
    budget is used even when there are fewer samples than CPUs.

    :param cpus: CPU budget of the run (-t)
    :param n_samples: number of samples to run SQANTI3-QC on
    :param jobs: maximum number of samples at once (-j), or 'auto'
    :param chunks: chunks of each sample (-n), or 'auto'
    :param available_cpus: CPUs this process may use
    :return: (samples that run at once, CPUs of each sample, chunks of each sample)
    """
    n_targets = n_samples if jobs == 'auto' else min(n_samples, jobs)
    max_workers, sample_cpus = chunk_cpu_plan(cpus, n_targets, available_cpus)
    sample_chunks = sample_cpus if chunks == 'auto' else chunks

    return max_workers, sample_cpus, sample_chunks

def thread_jobs(args) -> int:
    """Number of threads for the per-sample steps after SQANTI3-QC (UJC hashing and tables):
    -j, or with -j auto the CPUs of the run.

    :param args: SQANTI-reads arguments
    :return: number of samples handled at the same time
    """
    result = args.jobs
    if result == 'auto':
        result = max(1, min(args.cpus, available_cpu_count()))

    return result

def estimate_reads(reads_file: str) -> int:
    """Number of reads of the input file of a sample, for the memory estimates: the records
    of a BAM file from its index, or else the size of the file over INPUT_BYTES_PER_READ.

    :param reads_file: BAM, SAM, FASTQ, GTF or GFF file of the sample
    :return: estimated number of reads (at least 1)
    """
    result = None
    if reads_file.endswith(".bam"):
        try:
            with pysam.AlignmentFile(reads_file, check_sq=False) as alignment:
                result = alignment.mapped + alignment.unmapped
        except (ValueError, OSError):
            # No index: the counts are not stored anywhere else
            result = None
    if result is None:
        per_read = next((n for extension, n in INPUT_BYTES_PER_READ.items()
                         if reads_file.endswith(extension)), INPUT_BYTES_PER_READ_DEFAULT)
        result = os.path.getsize(reads_file) // per_read
    result = max(1, result)

    return result

def qc_memory_estimate(reads_file: str, chunks: int) -> int:
    """Estimated peak memory of the SQANTI3-QC of a sample.

    :param reads_file: input file of the sample (--isoforms of its QC)
    :param chunks: chunks the sample is split into (-n of its QC)
    :return: bytes
    """
    result = (QC_MEMORY_FIXED + chunks * QC_MEMORY_PER_CHUNK
              + estimate_reads(reads_file) * QC_MEMORY_PER_READ)

    return result

def tables_memory_estimate(classification_file: str, per_byte: float) -> int:
    """Estimated peak memory of the UJC step or of the tables of a sample, from the size of its
    classification (one row per read); 0 if the file is not there. A classification in Parquet
    is taken as the size of its text, from its number of rows.

    :param classification_file: classification of the sample
    :param per_byte: bytes of memory per byte of the file (UJC_MEMORY_PER_BYTE or
        TABLES_MEMORY_PER_BYTE)
    :return: bytes
    """
    result = 0
    if os.path.exists(classification_file):
        if classification_file.endswith(".parquet"):
            text_bytes = (pq.ParquetFile(classification_file).metadata.num_rows
                          * CLASSIFICATION_TEXT_BYTES_PER_ROW)
        else:
            text_bytes = os.path.getsize(classification_file)
        result = int(TABLES_MEMORY_FIXED + text_bytes * per_byte)

    return result

def memory_capped_jobs(jobs: int, sample_memory: list[int]) -> int:
    """Samples handled at the same time by a step whose threads each hold one sample: -j (or the
    CPUs of the run), lowered so that that many of the largest samples fit in the free memory.

    :param jobs: samples at once allowed by the CPUs
    :param sample_memory: estimated peak memory of the step for each sample, in bytes
    :return: samples at once, at least 1
    """
    result = jobs
    largest = max(sample_memory, default=0)
    if largest > 0:
        fit = max(1, memory_budget() // largest)
        if fit < jobs:
            reads_logger.info(f"Handling {fit} sample(s) at a time instead of {jobs}: the largest "
                              f"needs about {largest / 1e9:.1f} GB")
        result = min(jobs, fit)

    return result

def remove_qc_intermediates(sample_dir: str, keep: set[str]) -> None:
    """Remove the entries of the SQANTI3-QC folder of a sample that SQANTI-reads no longer
    reads. The alignments, the corrected FASTA, GTF and genePred of a sample with millions of
    reads take tens of GB, and a run with many samples would otherwise keep them all.

    :param sample_dir: SQANTI3-QC output folder of the sample
    :param keep: names of the files and folders of sample_dir to keep
    """
    for entry in os.scandir(sample_dir):
        if entry.name not in keep:
            if entry.is_dir(follow_symlinks=False):
                shutil.rmtree(entry.path)
            else:
                os.remove(entry.path)

def _run_qc_in_process(cmd, genome_dict, reference, keep_intermediates):
    """Run one SQANTI3-QC command inside this (forked) process, with the genome and the
    reference annotation that SQANTI-reads read once for all the samples.

    :param cmd: argv list of the SQANTI3-QC command (python sqanti3_qc.py ...)
    :param genome_dict: genome read by read_shared_inputs, or None to read it here
    :param reference: parsed reference annotation, or None to parse it here
    :param keep_intermediates: keep every QC output of the sample (--keep_intermediates)
    """
    from sqanti3_qc import run_qc
    from src.qc_argparse import qc_argparse
    # The log file inherited from SQANTI-reads is closed in this process only, so that
    # update_logger can point the QC log at the folder of the sample
    for handler in reads_logger.handlers:
        if isinstance(handler, logging.FileHandler):
            handler.close()
    qc_args = qc_argparse().parse_args(cmd[2:])
    # The QC writes no corrected FASTA, sorted BAM or indels table that would be removed below,
    # and keeps its copy of the alignments without sequences
    qc_args.alignment_outputs = keep_intermediates
    # The report of SQANTI-reads shows how many reads aligned, which the classification cannot tell
    qc_args.alignment_summary = True
    # A chunk killed for lack of memory ends this sample as a killed process would, so that
    # SQANTI-reads tells it from other errors
    try:
        run_qc(qc_args, genome_dict, reference)
    except WorkerKilledError as error:
        reads_logger.error(str(error))
        sys.exit(KILLED_EXIT_CODE)
    # After the QC, SQANTI-reads only reads the classification and the junctions (UJC step,
    # tables) and the alignment summary (report) of the sample; the tables are text, or Parquet
    # with --parquet
    if not keep_intermediates:
        remove_qc_intermediates(qc_args.dir, {f"{qc_args.output}_classification.txt",
                                              f"{qc_args.output}_junctions.txt",
                                              f"{qc_args.output}_classification.parquet",
                                              f"{qc_args.output}_junctions.parquet",
                                              f"{qc_args.output}_alignment_summary.txt", "logs"})

def _run_qc_samples(args, qc_cmds):
    """Run the SQANTI3-QC commands of the samples, several at once within the CPU budget.

    With the fork start method (Linux), the genome is read and the reference annotation parsed
    once here, and every sample runs in a forked process that shares them, instead of each
    sample reading its own copy. Otherwise each sample reads its own, as a separate run would.

    :param args: SQANTI-reads arguments
    :param qc_cmds: argv lists of the SQANTI3-QC commands, without -t and -n
    :raises RuntimeError: if the SQANTI3-QC of any sample fails
    """
    # The CPUs are shared among the samples that fit in memory at the same time, not among
    # samples that would wait for memory with their CPUs idle
    reads_files = [cmd[cmd.index("--isoforms") + 1] for cmd in qc_cmds]
    n_fit = max(1, memory_budget() // max(qc_memory_estimate(path, 1) for path in reads_files))
    max_workers, sample_cpus, sample_chunks = sample_cpu_plan(
        args.cpus, min(len(qc_cmds), n_fit), args.jobs, args.chunks, available_cpu_count())
    reads_logger.info(f"Running SQANTI3-QC for {len(qc_cmds)} sample(s): up to {max_workers} at "
                      f"the same time, with {sample_cpus} CPUs and {sample_chunks} chunks each")
    for cmd in qc_cmds:
        cmd += ["-t", str(sample_cpus), "-n", str(sample_chunks)]
    # The reference annotation is parsed as SQANTI3-QC parses it for a sample: without gene names
    # and IsoAnnotLite, which SQANTI-reads does not ask for
    shared = argparse.Namespace(refFasta=args.refFasta, refGTF=args.refGTF, dir=args.OUTPUT,
                                output="sqanti_reads", genename=False, isoAnnotLite=False)
    genome_dict, reference = read_shared_inputs(shared)
    # Samples start while their estimated peaks fit in the memory of the job, not only while the
    # memory in use is low: the QC of a sample takes most of its memory well after it starts
    memory = [qc_memory_estimate(path, sample_chunks) for path in reads_files]
    run_workers([(cmd[cmd.index("-o") + 1], _run_qc_in_process,
                  (cmd, genome_dict, reference, args.keep_intermediates))
                 for cmd in qc_cmds],
                max_workers, shared_inputs=genome_dict is not None, worker_memory=memory)

def _matches_file_acc(file_name: str, file_acc: str, extension: str) -> bool:
    """Tell whether a file name belongs to a file accession.

    The name must be the accession followed by the extension
    (sample1.fastq), or by a non-alphanumeric separator and any suffix
    (sample_A_pass.fastq). The separator stops sample1 from matching
    sample10.fastq. If the accession already ends in a separator, any
    suffix is accepted.

    Args:
        file_name: Base name of the file.
        file_acc: File accession from the design file.
        extension: fnmatch pattern of the extension, e.g. ".fastq".

    Returns:
        True if the file belongs to the accession.
    """
    suffix = file_name[len(file_acc):]
    result = (
        file_name.startswith(file_acc)
        and fnmatch.fnmatchcase(suffix, f"*{extension}")
        and (not file_acc[-1].isalnum() or not suffix[0].isalnum())
    )

    return result

def _find_sample_file(input_dir: str, file_acc: str,
                      extension: str | tuple[str, ...],
                      design_accs: list[str]) -> str | None:
    """Find the input file of one sample in the raw data directory.

    Files that belong to a longer accession of the design are left to
    that sample, so sample_A does not take sample_A_rep2_pass.fastq when
    sample_A_rep2 is also in the design. The accession is compared as
    plain text, so glob characters in it ([, *, ?) have no effect.

    Args:
        input_dir: Directory with the FASTQ/GTF files of the samples.
        file_acc: File accession of the sample.
        extension: fnmatch pattern of the extension, e.g. ".fastq", or
            a tuple of patterns, any of which can match.
        design_accs: File accessions of all the samples in the design.

    Returns:
        Path to the only file of the sample, or None if there is none.

    Raises:
        SystemExit: If several files match, since picking one of them
            would be arbitrary.
    """
    patterns = (extension,) if isinstance(extension, str) else extension
    longer_accs = [acc for acc in design_accs
                   if acc != file_acc and acc.startswith(file_acc)]
    file_names = os.listdir(input_dir) if os.path.isdir(input_dir) else []
    candidates = sorted(
        name for name in file_names
        if any(_matches_file_acc(name, file_acc, pattern)
               for pattern in patterns)
        and not any(_matches_file_acc(name, acc, pattern)
                    for acc in longer_accs for pattern in patterns)
        and os.path.isfile(os.path.join(input_dir, name))
    )
    if len(candidates) > 1:
        reads_logger.error(
            f"ERROR: Several files in {input_dir} match the file_acc "
            f"{file_acc} ({', '.join(candidates)}). Rename them or use a "
            "more specific file_acc in the design file."
        )
        sys.exit(-1)
    result = os.path.join(input_dir, candidates[0]) if candidates else None

    return result

def _needs_alignment(reads_file: str) -> bool:
    """Tell whether SQANTI3-QC aligns the reads of a file: FASTQ files and BAM/SAM files without
    @SQ header lines (unaligned reads) are aligned, BAM/SAM files with them are used as they are.

    :param reads_file: FASTQ, BAM or SAM file of a sample
    :return: True if the reads are aligned by SQANTI3-QC
    """
    result = True
    if reads_file.endswith((".bam", ".sam")):
        result = not has_reference_sequences(reads_file)

    return result

def _share_minimap2_index(args, align_cmds: list[list[str]]) -> str | None:
    """Give the SQANTI3-QC commands that align with minimap2 a single genome index, so that it is
    not built again by each sample. The index is --minimap2_index if given; otherwise, with two or
    more samples to align, it is built here with the same minimap2 options used to align.

    :param args: SQANTI-reads arguments (refFasta, OUTPUT, cpus and the minimap2 options)
    :param align_cmds: QC commands of the samples that minimap2 aligns; the index is added to them
    :return: the index built here, to remove once the QC runs end, or None if none was built
    :raises subprocess.CalledProcessError: if minimap2 fails to build the index
    """
    result = None
    index = args.minimap2_index
    if index is None and len(align_cmds) >= 2:
        index = os.path.join(args.OUTPUT, f"{os.path.basename(args.refFasta)}."
                                          f"{args.minimap2_preset.replace(':', '_')}.mmi")
        reads_logger.info(f"Building the minimap2 index {index}, shared by the {len(align_cmds)} "
                          f"samples to align")
        subprocess.check_call(minimap2_index_command(args.minimap2_preset, args.minimap2_args,
                                                     args.cpus, args.refFasta, index))
        result = index
    if index is not None:
        for cmd in align_cmds:
            cmd += ["--minimap2_index", index]

    return result

def get_method_runSQANTI3(args, df):

    qc_cmds = []
    # QC commands of the samples that minimap2 aligns, which share its genome index
    align_cmds = []
    design_accs = df['file_acc'].astype(str).tolist()
    for index, row in df.iterrows():
        file_acc = row['file_acc']
        sampleID = row['sampleID']
        
        # A sample with all its SQANTI3 outputs in sqanti_dirs is gathered from there (fast
        # mode); fill_design_table already checked that the QC of the others can be run
        if args.sqanti_dirs and not _missing_qc_outputs(args, sampleID, file_acc):
            if args.verbose:
                reads_logger.debug(f"[INFO] You inputted SQANTI3 directories, we will run sqanti_reads in fast mode for sample {os.path.join(args.sqanti_dirs, file_acc)}")
            continue
        
        # Check for .gtf or .gff file
        gtf_files = _find_sample_file(args.input_dir, str(file_acc), ".g*f", design_accs)
        reads_logger.debug(gtf_files)
        if gtf_files is not None:
            if not args.refFasta or os.path.isfile(args.refFasta) is False:
                reads_logger.error(f'[ERROR] You inputted gtf files to run SQANTI3 but no reference genome FASTA')
                sys.exit(-1)
            if os.path.isfile(args.refGTF) is False:
                reads_logger.error(f'[ERROR] You inputted gtf files to run SQANTI3 but no reference annotation GTF')
                sys.exit(-1)
            if args.verbose:
                reads_logger.debug(f'[INFO] You inputted gtfs, we will run sqanti_reads in simple mode for sample {gtf_files}')
            
            # Update output directory to be args.OUTPUT instead of args.dir.
            # Built as an argv list (not a shell string), which SQANTI3-QC's own parser reads
            # in the process of the sample, so paths with spaces or quotes stay literal.
            cmd_sqanti = [
                "python", f"{sqantiqcPath}/sqanti3_qc.py",
                "--isoforms", gtf_files,
                "--refGTF", args.refGTF,
                "--refFasta", args.refFasta,
                "--min_ref_len", str(args.min_ref_len),
                "--aligner_choice", args.aligner_choice,
                "-d", f"{args.OUTPUT}/{file_acc}",
                "-o", sampleID,
                "-s", str(args.sites),
                "--report", "skip",
            ]
            if getattr(args, "parquet", False):
                cmd_sqanti.append("--parquet")

            qc_cmds.append(cmd_sqanti)
            continue

        # Check for reads in a .bam or .sam file, used instead of a .fastq file of the same
        # sample. SQANTI3-QC uses the alignments of an aligned file, and aligns the reads of
        # an unaligned one (e.g. PacBio BAM, without @SQ header lines)
        aligned_files = _find_sample_file(args.input_dir, str(file_acc), ".[bs]am", design_accs)
        fastq_files = _find_sample_file(args.input_dir, str(file_acc), FASTQ_EXTENSIONS, design_accs)
        if aligned_files is not None and fastq_files is not None:
            reads_logger.info(f"Both {aligned_files} and {fastq_files} match file_acc {file_acc}: "
                              f"using the reads of {aligned_files}")
        reads_files = aligned_files if aligned_files is not None else fastq_files
        if reads_files is not None:
            if not args.refFasta or os.path.isfile(args.refFasta) is False:
                reads_logger.error(f'[ERROR] You inputted reads (fastq, bam or sam) but no reference genome FASTA')
                sys.exit(-1)
            if os.path.isfile(args.refGTF) is False:
                reads_logger.error(f'[ERROR] You inputted reads (fastq, bam or sam) but no reference annotation GTF')
                sys.exit(-1)
            if args.verbose:
                reads_logger.debug(f'[INFO] You inputted reads, we will run sqanti_reads in simple mode for sample {reads_files}')

            # Update output directory to be args.OUTPUT instead of args.dir.
            # Built as an argv list (not a shell string), which SQANTI3-QC's own parser reads
            # in the process of the sample, so paths with spaces or quotes stay literal.
            cmd_sqanti = [
                "python", f"{sqantiqcPath}/sqanti3_qc.py",
                "--isoforms", reads_files,
                "--refGTF", args.refGTF,
                "--refFasta", args.refFasta,
                "--min_ref_len", str(args.min_ref_len),
                "--aligner_choice", args.aligner_choice,
                "--strand_source", args.strand_source,
                "-d", f"{args.OUTPUT}/{file_acc}",
                "-o", sampleID,
                "-s", str(args.sites),
                "--report", "skip",
            ]
            if getattr(args, "parquet", False):
                cmd_sqanti.append("--parquet")
            # SQANTI3-QC tells aligned from unaligned BAM/SAM files; a fastq file is always mapped
            if aligned_files is None:
                cmd_sqanti.append("--fasta")
            # The minimap2 options only go to the samples that minimap2 aligns. '=' keeps a
            # value that starts with '-' from being taken for another option
            if args.aligner_choice == "minimap2" and _needs_alignment(reads_files):
                cmd_sqanti += ["--minimap2_preset", args.minimap2_preset,
                               f"--minimap2_args={args.minimap2_args}"]
                align_cmds.append(cmd_sqanti)

            reads_logger.debug(cmd_sqanti)
            qc_cmds.append(cmd_sqanti)
            continue

        # If none of the conditions are met, raise an error
        reads_logger.error(f"ERROR: The file_acc you included in your design file ({file_acc}) does not correspond to .fastq(.gz), .fq(.gz), .bam, .sam, .gtf or directories with junctions and classification files in the {args.sqanti_dirs} or {args.input_dir} directory")
        sys.exit(-1)

    # Run the per-sample SQANTI3-QC (simple mode), sharing the CPUs of the run among the samples
    if qc_cmds:
        built_index = _share_minimap2_index(args, align_cmds)
        try:
            _run_qc_samples(args, qc_cmds)
        finally:
            # The index built for this run is large (several GB for a mammalian genome)
            if built_index is not None:
                os.remove(built_index)

def novel_gene_loci(novel_df: pd.DataFrame) -> pd.Series:
    """Group the novel reads of all the samples into novel genes by exon overlap.

    Two reads belong to the same novel gene when an exon of one overlaps an exon of the other
    by at least 1 bp on the same chromosome and strand, directly or through other reads. Each
    gene is named after the outermost bounds of its exons (1-based, as in the GTF), so the same
    gene has the same name in every sample of the run.

    :param novel_df: one row per novel read, with columns chr, strand, start (0-based, as in
        the classification), end and jxn_string (junction chain; NaN for monoexons)
    :return: novel gene name of each read, with the index of novel_df
    """
    # Exons of each read: its span split by the introns of its junction chain. Chromosome
    # names may contain '_', so the introns are the numbers after the strand token.
    exon_rows = []
    for pos, (start, end, jxn) in enumerate(zip(novel_df["start"], novel_df["end"],
                                                novel_df["jxn_string"])):
        bounds = [int(start) + 1]
        if isinstance(jxn, str):
            tokens = jxn.split("_")
            strand_pos = max(i for i, token in enumerate(tokens) if token in ("+", "-", "."))
            for i, token in enumerate(tokens[strand_pos + 1:]):
                bounds.append(int(token) - 1 if i % 2 == 0 else int(token) + 1)
        bounds.append(int(end))
        exon_rows += [(pos, bounds[i], bounds[i + 1]) for i in range(0, len(bounds), 2)]
    exons = pd.DataFrame(exon_rows, columns=["read", "start", "end"], dtype="int64")
    exons["chr"] = novel_df["chr"].to_numpy()[exons["read"].to_numpy()]
    exons["strand"] = novel_df["strand"].to_numpy()[exons["read"].to_numpy()]
    exons = exons.sort_values(["chr", "strand", "start"], kind="stable")

    # An exon opens a new exon cluster when it starts after every earlier exon of its
    # chromosome and strand has ended. Reads that share an exon cluster, and clusters that
    # share a read, are one gene: connected components of the read-cluster graph.
    result = pd.Series(index=novel_df.index, dtype=object)
    if len(novel_df) > 0:
        keys = [exons["chr"], exons["strand"]]
        prev_end = exons.groupby(keys)["end"].cummax().groupby(keys).shift()
        exons["cluster"] = (prev_end.isna() | (exons["start"] > prev_end)).cumsum() - 1
        n_reads = len(novel_df)
        n_nodes = n_reads + int(exons["cluster"].max()) + 1
        graph = coo_matrix((np.ones(len(exons)),
                            (exons["read"].to_numpy(), n_reads + exons["cluster"].to_numpy())),
                           shape=(n_nodes, n_nodes))
        labels = connected_components(graph, directed=False)[1][:n_reads]
        exons["gene"] = labels[exons["read"].to_numpy()]
        genes = exons.groupby("gene").agg(chr=("chr", "first"), strand=("strand", "first"),
                                          start=("start", "min"), end=("end", "max"))
        names = ("novelGene_" + genes["chr"] + "_" + genes["strand"] + "_"
                 + genes["start"].astype(str) + "_" + genes["end"].astype(str))
        result = pd.Series(names.reindex(labels).to_numpy(), index=novel_df.index,
                           dtype=object)

    return result

def _ujc_paths(args, row):
    """Input and output path prefixes of a sample for the UJC step.

    :param args: SQANTI-reads arguments
    :param row: design row of the sample
    :return: (prefix of the SQANTI3-QC outputs, prefix of the SQANTI-reads outputs)
    """
    file_acc = row['file_acc']
    sampleID = row['sampleID']

    # Check if we processed this sample just now (in get_method_runSQANTI3)
    # If so, the output is already in args.OUTPUT.
    # If not (fast mode), the output is in args.dir.
    possible_input_path_new = os.path.join(args.OUTPUT, file_acc, sampleID)

    # We check for the classification file (text or Parquet) to confirm presence
    if os.path.exists(existing_table(f"{possible_input_path_new}_classification.txt")):
         inputPathPrefix = possible_input_path_new
    elif args.sqanti_dirs and os.path.exists(existing_table(os.path.join(args.sqanti_dirs, file_acc, f"{sampleID}_classification.txt"))):
         inputPathPrefix = os.path.join(args.sqanti_dirs, file_acc, sampleID)
    else:
         reads_logger.error(f"Could not find SQANTI3 output for sample {sampleID} in {args.OUTPUT} or {args.sqanti_dirs}")
         sys.exit(-1)

    # Output: Always args.OUTPUT (where we write modified files)
    outputPathPrefix = os.path.join(args.OUTPUT, file_acc, sampleID)

    # Create output directory if it doesn't exist
    os.makedirs(os.path.dirname(outputPathPrefix), exist_ok=True)

    return inputPathPrefix, outputPathPrefix

def _build_ujc_chains(inputPathPrefix, outputPathPrefix):
    """Write the junction chain of every multi-exon read of a sample to its tmp_UJC.txt
    file, in a single streaming awk pass over the junction table of the sample, or to its
    tmp_UJC.parquet file when the junction table is in Parquet.

    :param inputPathPrefix: prefix of the SQANTI3-QC outputs of the sample
    :param outputPathPrefix: prefix of the SQANTI-reads outputs of the sample
    """
    # Every multi-exon read's junction chain in a single streaming awk pass (see _UJC_AWK
    # above). This replaces the gffread -> gtftools -> bedtools pipeline whose gffread step
    # alone took ~11 h on a 6 GB GTF and whose gtftools step took ~75 min/sample.
    input_junctions = existing_table(f"{inputPathPrefix}_junctions.txt")
    if not os.path.exists(input_junctions):
        reads_logger.error(f"Input junction file not found: {input_junctions}")
        sys.exit(-1)

    # A chain file of the other format, left by an earlier run, would be read instead
    ujc_txt = f"{outputPathPrefix}tmp_UJC.txt"
    ujc_parquet = f"{outputPathPrefix}tmp_UJC.parquet"
    for path in (ujc_txt, ujc_parquet):
        if os.path.exists(path):
            os.remove(path)
    if input_junctions.endswith(".parquet"):
        _write_parquet_ujc_chains(input_junctions, ujc_parquet)
    else:
        # Invoke awk WITHOUT a shell: the program and the table path are passed as argv
        # elements and stdout is redirected through a Python file handle, so a sample
        # path containing spaces/quotes/other shell metacharacters cannot break the
        # command or inject anything. LC_ALL=C (via env, not a shell prefix) keeps
        # gawk out of slow multibyte-locale paths; the awk is otherwise I/O-bound.
        _awk_env = {**os.environ, "LC_ALL": "C"}
        try:
            with open(ujc_txt, "w") as _ujc_out:
                subprocess.check_call(["awk", _UJC_AWK, input_junctions],
                                      stdout=_ujc_out, env=_awk_env)
        except subprocess.CalledProcessError:
            reads_logger.error(f"ERROR building UJC chains (awk) from {input_junctions}")
            sys.exit(-1)

def _arrow_text(column: pa.Array | pa.ChunkedArray) -> pa.Array | pa.ChunkedArray:
    """Values of a column read from Parquet as the text of the table they were converted from.

    Integers give their digits and booleans TRUE/FALSE, as SQANTI3-QC writes them. Decimal
    numbers give the shortest text of their value, which is the text of the table for the
    numbers SQANTI3-QC writes.

    :param column: column of a table read from Parquet
    :return: the column as strings, nulls kept
    """
    if pa.types.is_boolean(column.type):
        result = pc.if_else(column, "TRUE", "FALSE")
    else:
        result = pc.cast(column, pa.string())

    return result

def _ujc_chain_table(table: pa.Table) -> pa.Table:
    """Junction chain of each read of a junction table whose reads all have their rows in it,
    as _UJC_AWK writes it.

    :param table: junction table with the columns isoform, chrom, strand,
        genomic_start_coord and genomic_end_coord, the rows of each read consecutive
    :return: table with the columns isoform and jxn_string, one row per read, in order
    """
    isoforms = _arrow_text(table["isoform"]).to_numpy(zero_copy_only=False)
    first_rows = np.flatnonzero(np.r_[True, isoforms[1:] != isoforms[:-1]])
    chroms = _arrow_text(table["chrom"]).to_numpy(zero_copy_only=False)[first_rows]
    strands = _arrow_text(table["strand"]).to_numpy(zero_copy_only=False)[first_rows]
    # "_<start>_<end>" of each intron, joined over the rows of each read
    introns = pc.binary_join_element_wise("", _arrow_text(table["genomic_start_coord"]),
                                          _arrow_text(table["genomic_end_coord"]), "_")
    introns = introns.to_numpy(zero_copy_only=False)
    chains = np.add.reduceat(introns, first_rows) if len(first_rows) else introns
    jxn_strings = [f"chr{chrom.removeprefix('chr')}_{strand}{chain}"
                   for chrom, strand, chain in zip(chroms, strands, chains)]
    result = pa.table({"isoform": pa.array(isoforms[first_rows], pa.string()),
                       "jxn_string": pa.array(jxn_strings, pa.string())})

    return result

def _write_parquet_ujc_chains(junctions_path: str, ujc_path: str,
                              batch_rows: int = UJC_PARQUET_BATCH_ROWS) -> None:
    """Write the junction chain of every multi-exon read of a sample, as _UJC_AWK does from
    the text table, from its junction table in Parquet to a Parquet table with the columns
    isoform and jxn_string.

    The table is read batch_rows rows at a time. The rows of a read are consecutive, so the
    rows of the last read of a batch are carried over to the next one.

    :param junctions_path: junction table of the sample in Parquet
    :param ujc_path: Parquet file to write
    :param batch_rows: rows read at a time
    """
    columns = ["isoform", "chrom", "strand", "genomic_start_coord", "genomic_end_coord"]
    schema = pa.schema([("isoform", pa.string()), ("jxn_string", pa.string())])
    writer = pq.ParquetWriter(ujc_path, schema, compression="zstd")
    carried = None
    for batch in pq.ParquetFile(junctions_path).iter_batches(batch_size=batch_rows,
                                                             columns=columns):
        table = pa.Table.from_batches([batch])
        if carried is not None:
            table = pa.concat_tables([carried, table])
        isoforms = _arrow_text(table["isoform"]).to_numpy(zero_copy_only=False)
        changes = np.flatnonzero(isoforms[1:] != isoforms[:-1]) + 1
        last_read = int(changes[-1]) if len(changes) else 0
        if last_read > 0:
            writer.write_table(_ujc_chain_table(table.slice(0, last_read)))
        carried = table.slice(last_read)
    if carried is not None and carried.num_rows > 0:
        writer.write_table(_ujc_chain_table(carried))
    writer.close()

def _read_text_columns(path: str, columns: list[str], header: bool = True) -> pd.DataFrame:
    """Read columns of a tab-separated table as text, as pd.read_csv(dtype="str") reads them.

    The table is parsed by pyarrow: the C parser of pandas took most of the UJC step on the
    classification of millions of reads. It is read and converted one block at a time, as the
    whole Arrow table plus its parse buffers and the Python strings of pandas, held at once,
    doubled the peak of the step. The values that pandas reads as missing by default are NaN,
    the rest are the text of the file. An empty file (a sample without multi-exon reads) is
    read by pandas, as pyarrow cannot read it. A table in Parquet (.parquet) is read one batch
    at a time and its values given as their text (_arrow_text).

    :param path: table file
    :param columns: names of the columns to read (header = True), or of all the columns of a
        file without header
    :param header: whether the first line of the file names its columns
    :return: the columns, in file order, as object columns of str and NaN
    """
    if path.endswith(".parquet"):
        # A table in Parquet names its columns; its values are given as their text
        parquet_file = pq.ParquetFile(path)
        file_columns = [col for col in parquet_file.schema_arrow.names if col in columns]
        frames = [pa.table([_arrow_text(batch.column(col)) for col in file_columns],
                           names = file_columns).to_pandas()
                  for batch in parquet_file.iter_batches(columns = file_columns)]
        if frames:
            result = pd.concat(frames, ignore_index = True)
        else:
            result = pd.DataFrame({col: pd.Series(dtype = object) for col in file_columns})
        del frames
    elif os.path.getsize(path) == 0:
        result = pd.read_csv(path, sep = "\t", names = columns, dtype = "str")
    else:
        reader = pa_csv.open_csv(
            path,
            read_options = pa_csv.ReadOptions(column_names = None if header else columns,
                                              block_size = TEXT_READ_BLOCK_SIZE),
            parse_options = pa_csv.ParseOptions(delimiter = "\t"),
            convert_options = pa_csv.ConvertOptions(
                include_columns = columns, column_types = {col: pa.string() for col in columns},
                null_values = PANDAS_NA_VALUES, strings_can_be_null = True))
        frames = [batch.to_pandas() for batch in reader]
        if frames:
            result = pd.concat(frames, ignore_index = True)
        else:
            result = reader.schema.empty_table().to_pandas()
        del frames
    # pyarrow gives None where pandas gives NaN
    for col in result.columns:
        missing = result[col].isna().to_numpy()
        if missing.any():
            values = result[col].to_numpy(dtype = object, copy = True)
            values[missing] = np.nan
            result[col] = values

    return result

def _read_ujc_chains(inputPathPrefix, outputPathPrefix):
    """Classification of a sample joined with the junction chains of its transcripts.

    :param inputPathPrefix: prefix of the SQANTI3-QC outputs of the sample
    :param outputPathPrefix: prefix of the SQANTI-reads outputs of the sample
    :return: DataFrame in the row order of the classification, with columns isoform, chr,
        start, end, strand, structural_category, associated_transcript and jxn_string
        (NaN for monoexons)
    """
    ## Pandas merge to the left
    input_classfile = existing_table(f"{inputPathPrefix}_classification.txt")
    if not os.path.exists(input_classfile):
         reads_logger.error(f"Input classification file not found: {input_classfile}")
         sys.exit(-1)

    # Classification columns: 0=isoform, 1=chrom, 2=start, 3=end, 4=strand,
    # 7=structural_category, 11=associated_transcript. (Earlier code mislabeled
    # col 2=start as "strand" and col 7=structural_category as "associated_transcript",
    # which corrupted the monoexon UJC — every monoexon got a unique, unshareable hash.)
    if input_classfile.endswith(".parquet"):
        header = pq.ParquetFile(input_classfile).schema_arrow.names
    else:
        header = pd.read_csv(input_classfile, sep = "\t", nrows = 0).columns
    clas_df = _read_text_columns(input_classfile, [header[i] for i in (0, 1, 2, 3, 4, 7, 11)])
    clas_df.columns = ["isoform", "chr", "start", "end", "strand", "structural_category", "associated_transcript"]
    ujc_df = _read_text_columns(existing_table(f"{outputPathPrefix}tmp_UJC.txt"),
                                ["isoform", "jxn_string"], header = False)

    # Each read has one junction chain: its chain is looked up by position, which gives the
    # table of the left merge (classification order, NaN without chain) without its join
    chain_isoforms = pd.Index(ujc_df["isoform"])
    if chain_isoforms.is_unique:
        positions = chain_isoforms.get_indexer(clas_df["isoform"])
        found = positions >= 0
        jxn_string = np.full(len(clas_df), np.nan, dtype = object)
        jxn_string[found] = ujc_df["jxn_string"].to_numpy(dtype = object)[positions[found]]
        merged_df = clas_df.assign(jxn_string = jxn_string)
    else:
        merged_df = pd.merge(clas_df, ujc_df, on = "isoform", how = "left")

    return merged_df

def _write_parquet_reads_classification(input_parquet: str, output_parquet: str,
                                        new_columns: pd.DataFrame,
                                        genes: pd.Series) -> None:
    """Write the reads classification of a sample from its classification in Parquet: the
    classification with the novel gene of each novel read as its associated_gene and the
    columns jxn_string and jxnHash appended, as the text reads classification is written.
    It is written one row group of the classification at a time, so a row group still holds
    the rows of one chromosome.

    :param input_parquet: classification of the sample in Parquet
    :param output_parquet: Parquet file to write
    :param new_columns: jxn_string and jxnHash of each read, in classification order
    :param genes: novel gene of each read (NaN for the other reads), in classification order
    """
    parquet_file = pq.ParquetFile(input_parquet)
    schema = parquet_file.schema_arrow.remove_metadata()
    gene_index = schema.get_field_index("associated_gene")
    for name in new_columns.columns:
        schema = schema.append(pa.field(name, pa.string()))
    gene_values = genes.to_numpy(dtype = object)
    writer = pq.ParquetWriter(output_parquet, schema, compression = "zstd")
    offset = 0
    for i in range(parquet_file.num_row_groups):
        table = parquet_file.read_row_group(i).replace_schema_metadata(None)
        rows = slice(offset, offset + table.num_rows)
        group_genes = gene_values[rows]
        has_gene = pd.notna(group_genes)
        if has_gene.any():
            associated = _arrow_text(table.column(gene_index)).to_numpy(zero_copy_only = False)
            associated[has_gene] = group_genes[has_gene]
            table = table.set_column(gene_index, schema.field(gene_index),
                                     pa.array(associated, pa.string()))
        for name in new_columns.columns:
            table = table.append_column(schema.field(name),
                                        pa.array(new_columns[name].to_numpy(dtype = object)[rows],
                                                 pa.string(), from_pandas = True))
        writer.write_table(table)
        offset += table.num_rows
    writer.close()

def make_UJC_hash(args, df):

    # Per-sample UJC hashing (single awk pass over the junction table + pandas). Each sample
    # writes only into its own output dir, so samples are independent and run in
    # parallel when --jobs>1 (thread pool: the work is subprocess/I/O dominated).
    # The novel reads of all the samples are grouped into novel genes in between, so that
    # a novel gene gets the same name in every sample.
    rows = [row for _, row in df.iterrows()]
    jobs = memory_capped_jobs(thread_jobs(args),
                              [tables_memory_estimate(
                                  existing_table(f"{_ujc_paths(args, row)[0]}_classification.txt"),
                                  UJC_MEMORY_PER_BYTE)
                               for row in rows])
    novel_reads = {}

    def _collect_novel(row):
        inputPathPrefix, outputPathPrefix = _ujc_paths(args, row)
        reads_logger.info("**** Calculating UJCs...")
        _build_ujc_chains(inputPathPrefix, outputPathPrefix)
        merged_df = _read_ujc_chains(inputPathPrefix, outputPathPrefix)
        novel = merged_df.loc[merged_df["structural_category"].isin(NOVEL_GENE_CATEGORIES),
                              ["isoform", "chr", "strand", "start", "end", "jxn_string"]]
        novel_reads[row['sampleID']] = novel.assign(sampleID=row['sampleID'])

    _run_parallel(_collect_novel, rows, jobs)
    novel_df = pd.concat([novel_reads[row['sampleID']] for row in rows], ignore_index=True)
    novel_df["gene"] = novel_gene_loci(novel_df)
    reads_logger.info(f"Grouped {len(novel_df)} novel reads into "
                      f"{novel_df['gene'].nunique()} novel genes")
    novel_genes = {sampleID: dict(zip(sample_df["isoform"], sample_df["gene"]))
                   for sampleID, sample_df in novel_df.groupby("sampleID")}

    def _one(row):
        inputPathPrefix, outputPathPrefix = _ujc_paths(args, row)
        merged_df = _read_ujc_chains(inputPathPrefix, outputPathPrefix)
        sample_genes = merged_df["isoform"].map(novel_genes.get(row['sampleID'], {}))

        # Fill in the UJC key for monoexons (multi-exon isoforms already have a
        # junction-chain jxn_string; monoexons have none). Vectorised over just the
        # monoexon subset instead of a per-row Python apply across every read — on
        # multi-million-read samples that apply dominated the "Calculating UJCs" step.
        #  - monoexon of a novel gene -> keyed by the novel gene, so all the monoexonic
        #    reads of a novel gene are one UJC, shared across samples;
        #  - other novel monoexon (no real associated_transcript) -> keyed by genomic span,
        #    so distinct loci stay distinct instead of collapsing to one novel UJC;
        #  - annotated monoexon -> keyed by reference transcript, so the same
        #    monoexonic transcript is one shared UJC across samples.
        mono = merged_df["jxn_string"].isna()
        if mono.any():
            sub = merged_df.loc[mono]
            at = sub["associated_transcript"]
            is_novel = at.isna() | at.isin(("novel", ""))
            novel_key = (sub["chr"] + "_" + sub["strand"] + "_" + sub["start"] + "_"
                         + sub["end"] + "_monoexon_" + sub["structural_category"])
            annot_key = (sub["chr"] + "_" + sub["strand"] + "_monoexon_"
                         + at.fillna("") + "_" + sub["structural_category"])
            gene_key = (sub["chr"] + "_" + sub["strand"] + "_monoexon_"
                        + sample_genes[mono] + "_" + sub["structural_category"])
            merged_df.loc[mono, "jxn_string"] = (novel_key.where(is_novel, annot_key)
                                                 .where(sample_genes[mono].isna(), gene_key))

        # Hash only the DISTINCT junction strings and broadcast back to every read.
        # Reads that share a UJC (the common case) collapse to a single sha256 call
        # instead of one per read — the dominant cost on large samples. Identical output.
        _hmap = {s: hashlib.sha256(s.encode("utf-8")).hexdigest()
                 for s in merged_df["jxn_string"].unique()}
        merged_df["jxnHash"] = merged_df["jxn_string"].map(_hmap)

        # Write only the two columns the paste actually appends (jxn_string, jxnHash);
        # the merge preserves the classification's row order, so a positional paste is
        # correct. Dropping the other four columns (incl. the long per-read isoform IDs)
        # avoids writing millions of discarded values to the temp file.
        input_classfile = existing_table(f"{inputPathPrefix}_classification.txt")
        ujc_file = existing_table(f"{outputPathPrefix}tmp_UJC.txt")
        temp_txt = f"{outputPathPrefix}_temp.txt"
        out_txt = f"{outputPathPrefix}_reads_classification.txt"
        out_parquet = f"{outputPathPrefix}_reads_classification.parquet"
        # A reads classification of the other format, left by an earlier run, would be read
        for path in (out_txt, out_parquet):
            if os.path.exists(path):
                os.remove(path)

        # A classification in Parquet gives a reads classification in Parquet, written one
        # row group at a time
        if input_classfile.endswith(".parquet"):
            _write_parquet_reads_classification(input_classfile, out_parquet,
                                                merged_df[["jxn_string", "jxnHash"]],
                                                sample_genes)
        else:
            merged_df[["jxn_string", "jxnHash"]].to_csv(temp_txt, index = False, sep = "\t")

            # Column-append the two new fields to the classification (what the old `paste`
            # did) in pure Python — no shell, so paths with spaces/special characters are
            # safe. The merge preserved row order, so line i of the temp file lines up with
            # line i of the classification (headers included). Lines are split on \n only
            # and \r is stripped, matching the old `cat | tr -d '\r'` + `paste` pipeline.
            # The associated_gene of a novel read (one novelGene_N per read in SQANTI3-QC)
            # is replaced by the novel gene it belongs to.
            genes = [None] + [g if isinstance(g, str) else None for g in sample_genes]
            with open(input_classfile, "r", newline = "\n") as _cf, \
                 open(temp_txt, "r", newline = "\n") as _tf, \
                 open(out_txt, "w", newline = "\n") as _of:
                for i, (_cl, _tl) in enumerate(zip(_cf, _tf)):
                    _cl = _cl.replace("\r", "").rstrip("\n")
                    if i == 0:
                        gene_col = _cl.split("\t").index("associated_gene")
                    elif genes[i] is not None:
                        fields = _cl.split("\t")
                        fields[gene_col] = genes[i]
                        _cl = "\t".join(fields)
                    _of.write(_cl + "\t" + _tl.replace("\r", "").rstrip("\n") + "\n")
            os.remove(temp_txt)
            # With --parquet, the reads classification of a text classification (one of
            # --sqanti_dirs) is written in Parquet too
            if getattr(args, "parquet", False):
                write_table_parquet(out_txt, out_parquet)
                os.remove(out_txt)

        os.remove(ujc_file)
        # The reads classification replaces the QC classification. The QC outputs of
        # --sqanti_dirs are the user's.
        if not args.keep_intermediates and inputPathPrefix == outputPathPrefix:
            os.remove(input_classfile)

    _run_parallel(_one, rows, jobs)

def main():
    global utilitiesPath
    global sqantiqcPath

    args = reads_argparser().parse_args()

    # Expand user paths (handle ~/) and absolute paths
    if args.sqanti_dirs:
        args.sqanti_dirs = os.path.abspath(os.path.expanduser(args.sqanti_dirs))
    if args.input_dir:
        args.input_dir = os.path.abspath(os.path.expanduser(args.input_dir))
    if args.OUTPUT:
        args.OUTPUT = os.path.abspath(os.path.expanduser(args.OUTPUT))
    if args.inDESIGN:
        args.inDESIGN = os.path.abspath(os.path.expanduser(args.inDESIGN))
    if args.refGTF:
        args.refGTF = os.path.abspath(os.path.expanduser(args.refGTF))
    if args.refFasta:
        args.refFasta = os.path.abspath(os.path.expanduser(args.refFasta))
    # Check the minimap2 arguments and index before running anything
    try:
        split_minimap2_args(args.minimap2_args)
    except ValueError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(-1)
    if args.minimap2_index:
        args.minimap2_index = os.path.abspath(os.path.expanduser(args.minimap2_index))
        if not os.path.isfile(args.minimap2_index):
            print(f"ERROR: --minimap2_index {args.minimap2_index} not found", file=sys.stderr)
            sys.exit(-1)
    # --qc_only makes the QC outputs that a later run gathers with --sqanti_dirs
    if args.QCONLY and args.sqanti_dirs:
        print("ERROR: --qc_only runs the SQANTI3-QC of the samples and --sqanti_dirs gathers "
              "existing QC outputs; use them in separate runs", file=sys.stderr)
        sys.exit(-1)
    if args.QCONLY and not args.refFasta:
        print("ERROR: --qc_only needs the reference genome (--refFasta)", file=sys.stderr)
        sys.exit(-1)

    # Ensure output directory exists
    if not os.path.exists(args.OUTPUT):
        os.makedirs(args.OUTPUT)

    # Set up logger
    if args.verbose:
        log_level = logging.DEBUG
    else:
        log_level = logging.INFO
    
    update_logger(reads_logger, args.OUTPUT, "reads", log_level)
    if args.QCONLY:
        reads_logger.info("--qc_only set: running only the SQANTI3-QC of each sample; UJC "
                          "hashing, tables and plots (and their options) are left to a run "
                          f"with --sqanti_dirs {args.OUTPUT}")

    # Check and read design file
    df = fill_design_table(args)
    
    # Save the processed design file to OUTPUT directory
    design_basename = os.path.basename(args.inDESIGN)
    new_design_path = os.path.join(args.OUTPUT, f"processed_{design_basename}")
    df.to_csv(new_design_path, index=False)
    
    # Update args to point to the new design file for downstream tools
    args.inDESIGN = new_design_path

    # Check method and run SQANTI3. A sample killed for lack of memory gives the exit code of a
    # killed process, so that a wrapper can retry with more memory
    try:
        get_method_runSQANTI3(args, df)
    except WorkerKilledError as error:
        reads_logger.error(f"{error} Exiting with code {KILLED_EXIT_CODE}")
        sys.exit(KILLED_EXIT_CODE)

    # Make UJC and hash. Not with --qc_only: the novel genes are grouped over all the samples,
    # so the hashing is left to the run that gathers them
    if not args.SKIPHASH and not args.QCONLY:
        make_UJC_hash(args, df)

    # The tables of each sample are text or Parquet as they were written (--parquet, or QC
    # outputs in Parquet in --sqanti_dirs): the design file names the files on disk
    if not args.QCONLY:
        df['classification_file'] = df['classification_file'].map(existing_table)
        df['junction_file'] = df['junction_file'].map(existing_table)
        df.to_csv(new_design_path, index=False)

    # Run plotting script directly as a function call
    if args.SKIPPLOTS or args.QCONLY:
        reads_logger.info(f"{'--qc_only' if args.QCONLY else '--skip_plots'} set: skipping "
                          "SQANTI-reads tables and plots generation.")
        return

    reads_logger.info("Running SQANTI-reads tables and plots generation...")

    prefix = args.PREFIX if args.PREFIX else "sqantiReads"

    from src.utilities.sqanti_reads_plots import run_reads_plots
    from src.utilities.sqanti_reads_config import load_config
    config = load_config(args.CONFIG)
    run_reads_plots(
        ref_gtf=args.refGTF,
        design_file=args.inDESIGN,
        out_dir=args.OUTPUT,
        prefix=prefix,
        factor=args.inFACTOR,
        gene_expression=args.ANNOTEXP,
        jxn_expression=args.JXNEXP,
        perc_coverage=args.PERCCOV,
        perc_junctions=args.PERCMAXJXN,
        factor_level=args.FACTORLVL,
        all_tables=args.ALLTABLES,
        pca_tables=args.PCATABLES,
        report=args.report,
        config=config,
        parquet=args.parquet,
        jobs=memory_capped_jobs(thread_jobs(args),
                                [tables_memory_estimate(path, TABLES_MEMORY_PER_BYTE)
                                 for path in df['classification_file']]),
    )


if __name__ == "__main__":
    main()
