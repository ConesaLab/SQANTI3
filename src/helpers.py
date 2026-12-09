import os
import re
import sys
import gzip
import itertools
import subprocess


from collections import Counter, defaultdict
from typing import Dict, Iterator, Optional
from Bio import SeqIO #type: ignore
from Bio.SeqIO.FastaIO import SimpleFastaParser #type: ignore
from Bio.SeqIO.QualityIO import FastqGeneralIterator #type: ignore
import pysam #type: ignore

from src.utilities.cupcake.sequence.err_correct_w_genome import err_correct
from src.utilities.cupcake.sequence.sam_to_gff3 import convert_sam_to_gff3, convert_sam_to_genepred

from src.config import seqid_rex1, seqid_rex2, seqid_fusion
from src.commands import (get_aligner_command, GFFREAD_PROG, SAMTOOLS_PROG, run_command, run_td2,
                          KILLED_EXIT_CODE, killed_by_sigkill, get_genepred_name)
from src.parsers import parse_TD2, parse_corrORF
from src.module_logging import qc_logger

# Bytes read at a time from the SAM text that samtools writes to a pipe
SAM_PIPE_BUFFER = 1 << 20

### Environment manipulation functions ###
def clean_isoform_id(seqid):
    """
    Keep the part of a sequence ID before '|' or the first space.
    For example, "PB.1.1|chr1:10-100|xxxxxx" becomes "PB.1.1".
    """
    return seqid.split('|')[0].split()[0]

def is_fastq_file(input_fasta):
    """
    :param input_fasta: fasta or fastq. Can be gzipped.
    :return: True if the file is FASTQ (first line starts with '@'), False if FASTA
    """
    open_function = gzip.open if input_fasta.endswith('.gz') else open
    with open_function(input_fasta, mode="rt") as h:
        return h.readline().startswith('@')

def uncompressed_size(input_file):
    """
    :param input_file: any file. Can be gzipped.
    :return: size in bytes of the file once decompressed (for plain files, the file size)
    """
    if not input_file.endswith('.gz'):
        return os.path.getsize(input_file)
    with gzip.open(input_file, mode="rb") as h:
        return sum(len(block) for block in iter(lambda: h.read(1 << 20), b''))

def is_alignment_file(input_file):
    """
    :return: True if the file is a BAM or SAM file (by its extension)
    """
    return input_file.endswith(('.bam', '.sam'))

def has_reference_sequences(alignment_file):
    """
    Tell aligned from unaligned reads in a BAM/SAM file: an alignment to a genome lists the genome
    sequences in its header (@SQ lines), while unaligned reads, such as the BAM files of PacBio, do not.

    :param alignment_file: BAM or SAM file
    :return: True if the header has @SQ lines
    :raises SystemExit: if the file cannot be read as BAM/SAM
    """
    try:
        alignment = pysam.AlignmentFile(alignment_file, check_sq=False)
    except (OSError, ValueError) as e:
        qc_logger.error(f"{alignment_file} cannot be read as a BAM/SAM file ({e}). Abort!")
        sys.exit(1)
    result = alignment.nreferences > 0
    alignment.close()

    return result

def read_fasta_fastq(input_fasta, with_quality=False):
    """
    Iterate over a FASTA or FASTQ file (autodetected, can be gzipped) without building SeqRecords,
    which is much faster for large read files.
    A BAM/SAM file of unaligned reads gives the read name and sequence of each primary record.

    :param with_quality: also give the base qualities, as a FASTQ quality string
    :return: generator of (title, sequence), or of (title, sequence, quality) with with_quality;
        title is the full header line without '>' or '@', and quality is None if the input has
        none (FASTA, or QUAL '*' in a BAM/SAM record)
    """
    if input_fasta.endswith('.bam'):
        with pysam.AlignmentFile(input_fasta, check_sq=False) as alignment:
            for read in alignment:
                if not (read.is_secondary or read.is_supplementary) and read.query_sequence:
                    if with_quality:
                        qualities = read.query_qualities
                        quality = None if qualities is None else pysam.qualities_to_qualitystring(qualities)
                        yield read.query_name, read.query_sequence, quality
                    else:
                        yield read.query_name, read.query_sequence
    elif input_fasta.endswith('.sam'):
        # Read as text: pysam cannot iterate over a SAM file without @SQ lines
        with open(input_fasta) as h:
            for line in h:
                fields = line.rstrip('\n').split('\t', 11)
                if not line.startswith('@') and not int(fields[1]) & (256 | 2048) and fields[9] != '*':
                    if with_quality:
                        yield fields[0], fields[9], fields[10] if fields[10] != '*' else None
                    else:
                        yield fields[0], fields[9]
    else:
        open_function = gzip.open if input_fasta.endswith('.gz') else open
        is_fastq = is_fastq_file(input_fasta)
        with open_function(input_fasta, mode="rt") as h:
            if is_fastq:
                for title, seq, quality in FastqGeneralIterator(h):
                    if with_quality:
                        yield title, seq, quality
                    else:
                        yield title, seq
            elif with_quality:
                for title, seq in SimpleFastaParser(h):
                    yield title, seq, None
            else:
                yield from SimpleFastaParser(h)

def find_isoform_id_collisions(input_fasta):
    """
    Find sequences that end up with the same ID after clean_isoform_id (or that already share an ID).
    Duplicated IDs give duplicated isoforms downstream (issue #216), so they must be detected before
    aligning.

    :param input_fasta: fasta or fastq, autodetected. Can be gzipped, or a BAM/SAM of unaligned reads.
    :return: dict of (clean ID --> list of original IDs), only for IDs shared by more than one sequence
    """
    originals = defaultdict(list)
    for title, _ in read_fasta_fastq(input_fasta):
        originals[clean_isoform_id(title)].append(title.split()[0])
    return {new_id: ids for new_id, ids in originals.items() if len(ids) > 1}

def rename_isoform_seqids(input_fasta, out_dir, keep_quality=False):
    """
    Rename input isoform fasta/fastq by extracting the first part of the sequence ID.

    Handles various ID formats by taking the content before '|' or space characters.
    For example:
    - "PB.1.1|chr1:10-100|xxxxxx" becomes "PB.1.1"
    - "transcript_name some_annotation" becomes "transcript_name"

    :param input_fasta: Could be either fasta or fastq, autodetect. Can be gzipped, or a BAM/SAM of unaligned reads.
    :param out_dir: directory for the output, so nothing is written next to the input (it may be read-only)
    :param keep_quality: if the input has base qualities (FASTQ, or a BAM/SAM with QUAL), write a FASTQ
        that keeps them, so the aligner copies them to the alignments; otherwise write a FASTA
    :return: output file (<out_dir>/<input name>.renamed.fasta or .renamed.fastq) with the cleaned up sequence IDs
    :raises ValueError: if keep_quality and some records have qualities and others do not
    """
    in_name = os.path.basename(input_fasta)
    if in_name.endswith('.gz'):
        in_name = in_name[:-3]
    out_prefix = os.path.join(out_dir, os.path.splitext(in_name)[0] + '.renamed')

    if keep_quality:
        # The first record tells whether the input has qualities
        records = read_fasta_fastq(input_fasta, with_quality=True)
        first = next(records, None)
        with_quality = first is not None and first[2] is not None
        out_file = out_prefix + ('.fastq' if with_quality else '.fasta')
        with open(out_file, mode='wt') as f:
            for title, seq, quality in itertools.chain([first] if first is not None else [], records):
                if with_quality and quality is None:
                    raise ValueError(f"{input_fasta}: {title} has no base qualities, unlike the first record")
                if with_quality:
                    f.write(f"@{clean_isoform_id(title)}\n{seq}\n+\n{quality}\n")
                else:
                    f.write(f">{clean_isoform_id(title)}\n{seq}\n")
    else:
        out_file = out_prefix + '.fasta'
        with open(out_file, mode='wt') as f:
            for title, seq in read_fasta_fastq(input_fasta):
                f.write(f">{clean_isoform_id(title)}\n{seq}\n")
    return out_file

### Input/Output functions ###
def get_corr_filenames(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    corrGTF = corrPathPrefix + "_corrected.gtf"
    corrSAM = corrPathPrefix + "_corrected.sam"
    corrFASTA = corrPathPrefix + "_corrected.fasta"
    corrORF = corrPathPrefix + "_corrected.faa"
    corrCDS_GTF_GFF = corrPathPrefix + "_corrected.cds.gff3"
    return corrGTF, corrSAM, corrFASTA, corrORF, corrCDS_GTF_GFF

def get_corr_bam_name(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    return corrPathPrefix + "_corrected.bam"

def sort_and_index_alignment(corrSAM, corrBAM, cpus):
    """
    Write the alignments of the isoforms as a BAM sorted by position and indexed, which IGV and
    IsoQuant read as it is, and remove the SAM: the SAM is only used while SQANTI3 runs.
    A CSI index is written instead of a BAI index if a genome sequence is too long for BAI (2^29 bp).

    :param corrSAM: corrected SAM file, removed once the BAM is written
    :param corrBAM: sorted BAM file to write, indexed as <corrBAM>.bai or <corrBAM>.csi
    :param cpus: threads for samtools
    """
    logFile = f"{os.path.dirname(corrBAM)}/logs/samtools_sort.log"
    cmd = f"{SAMTOOLS_PROG} sort -@ {cpus} -o {corrBAM} {corrSAM}"
    run_command(cmd, qc_logger, logFile, description="sorting the alignments as BAM")
    with pysam.AlignmentFile(corrBAM, check_sq=False) as bam:
        index_option = "-c " if any(length >= 2**29 for length in bam.lengths) else ""
    logFile = f"{os.path.dirname(corrBAM)}/logs/samtools_index.log"
    cmd = f"{SAMTOOLS_PROG} index {index_option}-@ {cpus} {corrBAM}"
    run_command(cmd, qc_logger, logFile, description="indexing the BAM of the alignments")
    os.remove(corrSAM)
    qc_logger.info(f"Alignments of the isoforms written to {corrBAM}")

def get_supplementary_name(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    return corrPathPrefix + "_supplementary_alignments.txt"

def report_non_primary_alignments(sam_file, out_file):
    """
    SQANTI3 only uses the primary alignment of each isoform. Isoforms that also have supplementary
    (split/chimeric) or secondary alignments are reported here, with all their alignments, so that
    the information is not lost (issue #216).

    :return: number of isoforms with non-primary alignments. out_file is only written if > 0.
    """
    def records():
        with open(sam_file) as f:
            for line in f:
                if line.startswith('@'):
                    continue
                raw = line.split('\t', 6)
                if raw[2] == '*':
                    continue
                yield raw

    split_ids = {raw[0] for raw in records() if int(raw[1]) & (256 | 2048)}
    if not split_ids:
        return 0

    with open(out_file, 'w') as out:
        out.write("isoform\talignment\tchrom\tstrand\tstart\tend\tMAPQ\n")
        for qid, flag, chrom, pos, mapq, cigar, _ in records():
            if qid not in split_ids:
                continue
            flag = int(flag)
            kind = "supplementary" if flag & 2048 else "secondary" if flag & 256 else "primary"
            ref_len = sum(int(n) for n, op in re.findall(r'(\d+)([MDN=X])', cigar))
            start = int(pos)
            out.write(f"{qid}\t{kind}\t{chrom}\t{'-' if flag & 16 else '+'}\t{start}\t{start + ref_len - 1}\t{mapq}\n")
    return len(split_ids)

def get_unmapped_name(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    return corrPathPrefix + "_unmapped.txt"

def report_unmapped_isoforms(isoforms_fasta, sam_file, out_file):
    """
    Isoforms without a primary alignment are dropped from all SQANTI3 outputs. They are listed here.
    The input FASTA is compared against the SAM instead of looking for unmapped records (flag 4),
    because not every aligner writes unmapped sequences to the SAM.
    With an aligned BAM/SAM as input (isoforms_fasta None) there is no list of input sequences, so the
    unmapped records (flag 4) are listed: isoforms that the aligner did not write cannot be reported.

    :return: number of unmapped isoforms. out_file is only written if > 0.
    """
    mapped_ids = set()
    unmapped_records = []
    with open(sam_file) as f:
        for line in f:
            if line.startswith('@'):
                continue
            qid, flag, chrom = line.split('\t', 3)[:3]
            if chrom != '*' and not int(flag) & (4 | 256 | 2048):
                mapped_ids.add(qid)
            elif isoforms_fasta is None and int(flag) & 4 and not int(flag) & (256 | 2048):
                seq = line.split('\t', 10)[9]
                unmapped_records.append((qid, len(seq) if seq != '*' else 'NA'))

    if isoforms_fasta is None:
        unmapped = unmapped_records
    else:
        unmapped = [(title.split()[0], len(seq)) for title, seq in read_fasta_fastq(isoforms_fasta)
                    if title.split()[0] not in mapped_ids]
    if not unmapped:
        return 0

    with open(out_file, 'w') as out:
        out.write("isoform\tlength\n")
        for qid, length in unmapped:
            out.write(f"{qid}\t{length}\n")
    return len(unmapped)

def warn_supplementary(n_split, supplementary_file, in_chunk=False):
    """
    Log the isoforms with supplementary/secondary alignments. Same message with and without chunks:
    inside a chunk it is only a debug line, since the chunk file is deleted after combine_alignment_outputs
    merges it and logs the warning with the final path.
    """
    if n_split == 0:
        return
    if in_chunk:
        qc_logger.debug(f"Chunk: {n_split} isoforms have supplementary or secondary alignments.")
    else:
        qc_logger.warning(f"{n_split} isoforms have supplementary or secondary alignments (e.g. chimeric "
                          f"or split sequences). Only their primary alignment is used. "
                          f"All their alignments are listed in {supplementary_file}")

def warn_unmapped(n_unmapped, unmapped_file, in_chunk=False):
    """
    Log the isoforms that could not be aligned. See warn_supplementary for the chunk behaviour.
    """
    if n_unmapped == 0:
        return
    if in_chunk:
        qc_logger.debug(f"Chunk: {n_unmapped} isoforms could not be aligned to the genome.")
    else:
        qc_logger.warning(f"{n_unmapped} isoforms could not be aligned to the genome and are not included "
                          f"in the SQANTI3 output. They are listed in {unmapped_file}")

def get_alignment_summary_name(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    return corrPathPrefix + "_alignment_summary.txt"

# Operations of a CIGAR string, as (length, operation) pairs
CIGAR_OPERATION_REX = re.compile(r'(\d+)([MIDNSHP=X])')
# Edit distance to the reference (NM tag) among the optional fields of a SAM record
NM_TAG_REX = re.compile(r'(?:^|\t)NM:i:(\d+)')
# Rows of the alignment summary that count reads, in the order they are written; the
# histograms of the mapping quality ('mapq') and of the identity ('identity') follow them
ALIGNMENT_READ_COUNTS = ("reads", "mapped", "unmapped", "supplementary")

def alignment_identity(cigar: str, tags: str) -> float | None:
    """
    Gap-compressed identity of one alignment, as cramino (NanoPack2) reports it: an insertion or a
    deletion counts as one difference whatever its length, so that a few long deletions do not
    hide the error rate of the reads, and introns (N) and clipped bases are not counted.
    identity = 1 - (mismatches + gaps) / (aligned bases + gaps), with the mismatches taken from the
    NM tag (which also counts the inserted and deleted bases) or, without it, from the X
    operations of a CIGAR string with =/X.

    :param cigar: CIGAR string of the alignment
    :param tags: optional fields of the SAM record, tab-separated
    :return: identity between 0 and 1, or None without NM tag or =/X operations
    """
    aligned = 0
    gap_bases = 0
    gaps = 0
    mismatches_x = 0
    has_match_ops = False
    for length, operation in CIGAR_OPERATION_REX.findall(cigar):
        if operation in 'M=X':
            aligned += int(length)
            has_match_ops = has_match_ops or operation != 'M'
            if operation == 'X':
                mismatches_x += int(length)
        elif operation in 'ID':
            gap_bases += int(length)
            gaps += 1
    nm_tag = NM_TAG_REX.search(tags)
    if nm_tag is not None:
        mismatches = int(nm_tag.group(1)) - gap_bases
    elif has_match_ops:
        mismatches = mismatches_x
    else:
        mismatches = None
    result = None
    if mismatches is not None and aligned + gaps > 0:
        result = 1 - (mismatches + gaps) / (aligned + gaps)

    return result

def write_alignment_summary(counts: Counter, out_file: str) -> None:
    """
    Write an alignment summary table: one row per measure and value, with its number of reads.
    The read counts come first (value 'all'), then the mapping qualities and the identities
    (rounded to 0.001) of the primary alignments, in increasing order.

    :param counts: reads per (measure, value)
    :param out_file: path of the table
    """
    histograms = sorted((key for key in counts if key[0] not in ALIGNMENT_READ_COUNTS),
                        key=lambda key: (key[0] != 'mapq', float(key[1])))
    with open(out_file, 'w') as out:
        out.write("measure\tvalue\treads\n")
        for measure in ALIGNMENT_READ_COUNTS:
            out.write(f"{measure}\tall\t{counts[(measure, 'all')]}\n")
        for measure, value in histograms:
            out.write(f"{measure}\t{value}\t{counts[(measure, value)]}\n")

def summarize_alignments(sam_file: str, n_unmapped: int, out_file: str) -> None:
    """
    Alignment summary of the reads, for the report of SQANTI-reads: the reads (aligned plus not
    aligned), those with a primary alignment, those that did not align, those that were also split
    into supplementary alignments (chimeric reads), and the mapping quality and gap-compressed
    identity (alignment_identity) of the primary alignments. The classification only holds the
    aligned reads, so without this table a sample where few reads aligned looks normal.
    The table holds counts only, so the tables of the chunks add up (combine_alignment_summaries).

    :param sam_file: alignments of the reads
    :param n_unmapped: reads that did not align (report_unmapped_isoforms)
    :param out_file: alignment summary table (write_alignment_summary)
    """
    counts = Counter()
    supplementary_ids = set()
    with open(sam_file) as f:
        for line in f:
            if not line.startswith('@'):
                fields = line.split('\t', 11)
                flag = int(fields[1])
                if flag & 2048:
                    supplementary_ids.add(fields[0])
                elif fields[2] != '*' and not flag & (4 | 256):
                    counts[("mapped", "all")] += 1
                    counts[("mapq", fields[4])] += 1
                    identity = alignment_identity(fields[5], fields[11] if len(fields) > 11 else '')
                    if identity is not None:
                        counts[("identity", f"{identity:.3f}")] += 1
    counts[("unmapped", "all")] = n_unmapped
    counts[("supplementary", "all")] = len(supplementary_ids)
    counts[("reads", "all")] = counts[("mapped", "all")] + n_unmapped
    write_alignment_summary(counts, out_file)

def combine_alignment_summaries(in_files: list[str], out_file: str) -> None:
    """
    Add up the alignment summaries of the chunks of a run (summarize_alignments). A read and all
    its records go to the same chunk, so the counts of the chunks do not overlap.

    :param in_files: alignment summaries of the chunks
    :param out_file: alignment summary of the run
    """
    counts = Counter()
    for in_file in in_files:
        with open(in_file) as h:
            next(h)
            for line in h:
                measure, value, reads = line.rstrip('\n').split('\t')
                counts[(measure, value)] += int(reads)
    write_alignment_summary(counts, out_file)

def get_isoform_hits_name(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    isoform_hits_name = corrPathPrefix + "_isoform_hits.txt"
    return isoform_hits_name

def get_class_junc_filenames(outdir, prefix):
    outputPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    outputClassPath = outputPathPrefix + "_classification.txt"
    outputJuncPath = outputPathPrefix + "_junctions.txt"
    return outputClassPath, outputJuncPath

def get_pickle_filename(outdir, prefix):
    pklPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    pklFilePath = pklPathPrefix + ".isoforms_info.pkl"
    return pklFilePath


def get_spill_dir(outdir, prefix):
    """Temporary folder of the classified isoforms of a run, one file per chromosome."""
    return os.path.join(os.path.abspath(outdir), prefix + "_classified_by_chromosome")

def get_omitted_name(outdir, prefix):
    corrPathPrefix = os.path.abspath(os.path.join(outdir, prefix))
    omitted_name = corrPathPrefix + "_omitted_due_to_min_ref_len.txt"
    return omitted_name

def align_isoforms(outdir, corrSAM, cpus, genome, isoforms, aligner_choice,
                   gmap_index=None, annotation=None, minimap2_preset="splice", minimap2_args="",
                   minimap2_index=None):
    """
    Clean up the isoform IDs and align the isoforms to the genome as corrSAM,
    unless corrSAM already exists. Returns the file with the cleaned up isoforms.
    minimap2_preset and minimap2_args set the minimap2 options (--minimap2_preset, --minimap2_args),
    and minimap2_index is a prebuilt genome index to align with (--minimap2_index).
    """
    qc_logger.info("Cleaning up isoform IDs...")
    # minimap2 copies the base qualities of a FASTQ to the alignments; the other aligners get a FASTA
    isoforms = rename_isoform_seqids(isoforms, outdir, keep_quality=aligner_choice == "minimap2")
    qc_logger.debug(f"Cleaned up isoform fasta file written to: {isoforms}")

    if os.path.exists(corrSAM):
        qc_logger.info(f"Aligned SAM {corrSAM} already exists. Using it...")
    else:
        logFile = f"{os.path.dirname(corrSAM)}/logs/{aligner_choice}_alignment.log"
        cmd = get_aligner_command(aligner_choice, genome, isoforms, annotation,
                                  outdir,corrSAM, cpus, gmap_index,
                                  minimap2_preset=minimap2_preset, minimap2_args=minimap2_args,
                                  minimap2_index=minimap2_index)
        run_command(cmd,qc_logger, logFile,description="aligning reads")
    return isoforms

def alignment_sam_lines(alignment: str, cpus: int, log_file: str) -> Iterator[str]:
    """
    Yield the lines of a BAM/SAM file as SAM text, header first, as samtools view -h writes them,
    without writing them to disk.

    :param alignment: BAM or SAM file
    :param cpus: threads for samtools
    :param log_file: file for the messages of samtools
    :raises SystemExit: if samtools fails
    """
    os.makedirs(os.path.dirname(log_file), exist_ok=True)
    with open(log_file, 'w') as log:
        process = subprocess.Popen([SAMTOOLS_PROG, 'view', '-h', '-@', str(cpus), alignment],
                                   stdout=subprocess.PIPE, stderr=log, text=True,
                                   bufsize=SAM_PIPE_BUFFER)
        yield from process.stdout
        process.stdout.close()
        status = process.wait()
    if status != 0:
        qc_logger.error(f"samtools could not read {alignment} (exit code {status}). See {log_file}")
        sys.exit(1)

def without_sequence(line: str) -> str:
    """
    SAM line with '*' as the sequence and the base qualities of a mapped record. Header lines
    and unmapped records are returned as they are: the length of an unmapped read is reported.

    :param line: SAM line, with its newline
    :return: the line, without the sequence and qualities of a mapped record
    """
    result = line
    if not line.startswith('@'):
        fields = line.split('\t', 11)
        if len(fields) >= 11 and not int(fields[1]) & 4:
            fields[9] = '*'
            fields[10] = '*' if len(fields) > 11 else '*\n'
            result = '\t'.join(fields)

    return result

class AlignmentGenomeCheck:
    """
    Check, one SAM line at a time, that an alignment was made against the reference genome: the
    reference sequences of the SAM header (@SQ) that are also in the genome must have the same
    length, and every aligned record must be on a sequence of the genome. Header sequences without
    alignments may be missing from the genome (e.g. alternative contigs of a full assembly against
    a primary assembly). With strand_source "tag", warn once if no spliced alignment has a strand
    tag (ts or XS).
    """

    def __init__(self, genome_lengths: dict[str, int], strand_source: str):
        """
        :param genome_lengths: length of each sequence of the reference genome, by name
        :param strand_source: "tag" or "flag"
        """
        self.genome_lengths = genome_lengths
        self.strand_source = strand_source
        self.wrong_length = []
        self.missing = set()
        self.spliced = False
        self.strand_tag = False

    def add(self, line: str) -> None:
        """
        Check one SAM line.

        :param line: header line or alignment record
        """
        if line.startswith('@SQ'):
            fields = dict(field.split(':', 1) for field in line.rstrip('\n').split('\t')[1:] if ':' in field)
            name = fields.get('SN')
            if name in self.genome_lengths and int(fields.get('LN', -1)) != self.genome_lengths[name]:
                self.wrong_length.append(f"{name} ({fields.get('LN')} in the alignment, "
                                         f"{self.genome_lengths[name]} in the genome)")
        elif not line.startswith('@'):
            raw = line.split('\t', 6)
            if raw[2] != '*' and raw[2] not in self.genome_lengths:
                self.missing.add(raw[2])
            if 'N' in raw[5]:
                self.spliced = True
                self.strand_tag = self.strand_tag or '\tts:A:' in line or '\tXS:A:' in line

    def finish(self, sam_files: list[str], description: str) -> None:
        """
        Abort if the alignment does not match the genome, after removing the SAM files written from
        it, so that a new run does not use them. Otherwise warn if it has no strand tags.

        :param sam_files: SAM files written from the alignment
        :param description: name of the alignment in the warning
        :raises SystemExit: if the alignment does not match the genome
        """
        if self.wrong_length or self.missing:
            for sam_file in sam_files:
                if os.path.exists(sam_file):
                    os.remove(sam_file)
            if self.wrong_length:
                qc_logger.error(f"{len(self.wrong_length)} sequences have another length in --refFasta than "
                                f"in the alignment header: {', '.join(self.wrong_length[:10])}")
            if self.missing:
                qc_logger.error(f"Isoforms are aligned to {len(self.missing)} sequences missing from --refFasta: "
                                f"{', '.join(sorted(self.missing)[:10])}")
            qc_logger.error("The input alignment must be made against the genome given with --refFasta. Abort!")
            sys.exit(1)
        if self.strand_source == "tag" and self.spliced and not self.strand_tag:
            qc_logger.warning(f"No spliced alignment in {description} has a strand tag (ts or XS), so the "
                              f"strand of every isoform comes from the SAM flag. With minimap2, align with "
                              f"-ax splice (which writes ts) to orient the reads by their splice sites.")

def use_aligned_isoforms(corrSAM: str, cpus: int, alignment: str, genome_lengths: dict[str, int],
                         strand_source: str = "tag", keep_sequences: bool = True) -> None:
    """
    Write the isoforms already aligned to the genome (input BAM/SAM) as corrSAM, in place of aligning
    them, unless corrSAM already exists. The read names are kept as they are in the alignment. The
    alignment is checked against the genome as it is written (see AlignmentGenomeCheck).

    :param corrSAM: SAM file to write
    :param cpus: threads for samtools
    :param alignment: input BAM or SAM file
    :param genome_lengths: length of each sequence of the reference genome, by name
    :param strand_source: "tag" or "flag", only used to warn when the alignment has no strand tags
    :param keep_sequences: keep the sequence and qualities of the mapped records. Nothing that
        reads corrSAM uses them, only the BAM of the alignments written from it
    :raises SystemExit: if the alignment was not made against the reference genome
    """
    if os.path.exists(corrSAM):
        qc_logger.info(f"Aligned SAM {corrSAM} already exists. Using it...")
    else:
        qc_logger.info(f"Using the alignments of {alignment} instead of aligning the isoforms")
        check = AlignmentGenomeCheck(genome_lengths, strand_source)
        log_file = f"{os.path.dirname(corrSAM)}/logs/samtools_view.log"
        with open(corrSAM, 'w') as out:
            for line in alignment_sam_lines(alignment, cpus, log_file):
                check.add(line)
                out.write(line if keep_sequences else without_sequence(line))
        check.finish([corrSAM], corrSAM)

def check_alignment_genome(sam_file: str, genome_lengths: dict[str, int], strand_source: str) -> None:
    """
    Check that a SAM file was made against the reference genome (see AlignmentGenomeCheck).

    :param sam_file: SAM file with header. It is removed if the check fails, so a new run does not use it
    :param genome_lengths: length of each sequence of the reference genome, by name
    :param strand_source: "tag" or "flag"
    :raises SystemExit: if the alignment does not match the genome
    """
    check = AlignmentGenomeCheck(genome_lengths, strand_source)
    with open(sam_file) as f:
        for line in f:
            check.add(line)
    check.finish([sam_file], sam_file)

def sequence_correction(
    outdir: str,
    output: str,
    cpus: int,
    chunks: int,
    fasta: bool,
    genome_dict: Dict[str, str],
    badstrandGTF: str,
    genome: str,
    isoforms: str,
    aligner_choice: str,
    gmap_index: Optional[str] = None,
    annotation: Optional[str] = None,
    strand_source: str = "tag",
    aligned: bool = False,
    minimap2_preset: str = "splice",
    minimap2_args: str = "",
    minimap2_index: Optional[str] = None,
    write_fasta: bool = True,
    alignment_outputs: bool = True,
    alignment_summary: bool = False,
    write_gtf: bool = True
    ) -> None:
    """
    Use the reference genome to correct the sequences (unless a pre-corrected GTF is given)

    strand_source: "tag" or "flag", how aligned isoforms are oriented (see BioReaders.transcript_strand)
    aligned: isoforms is a BAM/SAM with the sequences already aligned to the genome
    minimap2_preset, minimap2_args, minimap2_index: minimap2 options (--minimap2_preset,
    --minimap2_args, --minimap2_index)
    write_fasta: with a GTF as input, write the corrected FASTA (needs_corrected_fasta)
    alignment_outputs: False when only the classification and the junctions are kept
    (SQANTI-reads): the aligned input is written to corrSAM without sequences and qualities, and
    the alignments give no corrected FASTA unless write_fasta asks for it
    alignment_summary: also write the alignment summary of the reads (summarize_alignments), for
    the report of SQANTI-reads
    write_gtf: False when nothing reads the corrected GTF of the alignments (SQANTI-reads): their
    genePred (get_genepred_name) is written directly instead, the same as from the GTF
    """
    qc_logger.info("**** Correcting sequences")
    corrGTF, corrSAM, corrFASTA, _ , _ = get_corr_filenames(outdir, output)
    n_cpu = max(1, cpus // chunks)

    # Step 1. IF GFF or GTF is provided, make it into a genome-based fasta
    #         IF sequence is provided, align as SAM then correct with genome
    if os.path.exists(corrFASTA):
        qc_logger.info(f"Error corrected FASTA {corrFASTA} already exists. Using it...")
    else:
        qc_logger.info("Correcting fasta")
        if fasta or aligned:
            if aligned:
                genome_lengths = {name: len(record) for name, record in genome_dict.items()}
                use_aligned_isoforms(corrSAM, n_cpu, isoforms, genome_lengths, strand_source,
                                     keep_sequences=alignment_outputs)
            else:
                isoforms = align_isoforms(outdir, corrSAM, n_cpu, genome, isoforms, aligner_choice,
                                          gmap_index, annotation, minimap2_preset, minimap2_args,
                                          minimap2_index)

            # Only primary alignments are used downstream; report the rest (issue #216)
            # Inside a chunk of a parallel run (chunks > 1), the warnings are logged after combining the chunks
            supplementary_file = get_supplementary_name(outdir, output)
            n_split = report_non_primary_alignments(corrSAM, supplementary_file)
            warn_supplementary(n_split, supplementary_file, in_chunk=chunks > 1)

            # Isoforms that did not align are dropped from all outputs; report them
            unmapped_file = get_unmapped_name(outdir, output)
            n_unmapped = report_unmapped_isoforms(None if aligned else isoforms, corrSAM, unmapped_file)
            warn_unmapped(n_unmapped, unmapped_file, in_chunk=chunks > 1)
            if alignment_summary:
                summarize_alignments(corrSAM, n_unmapped, get_alignment_summary_name(outdir, output))

            # The renamed copy of the input is only needed until here, and it is rebuilt on every run.
            # Remove it: for SQANTI-reads it is a full copy of the reads.
            if fasta:
                os.remove(isoforms)

            # error correct the genome (input: corrSAM, output: corrFASTA)
            if write_fasta or alignment_outputs:
                err_correct(genome, corrSAM, corrFASTA, genome_dict=genome_dict, strand_source=strand_source)
                qc_logger.debug(f"The corrected fasta file has been written to: {corrFASTA}")
            # convert SAM to GFF --> GTF, or straight to the genePred that the GTF would give
            if write_gtf:
                n_skipped = convert_sam_to_gtf(corrSAM, corrGTF, os.path.basename(genome).split('.')[0],
                                               n_cpu, strand_source, f"{outdir}/logs/normalize_gtf.log")
                qc_logger.info(f"Skipped {n_skipped} unmapped SAM records when converting the alignments to GTF.")
            else:
                n_skipped = convert_sam_to_genepred(corrSAM, get_genepred_name(corrGTF), n_cpu,
                                                    strand_source)
                qc_logger.info(f"Skipped {n_skipped} unmapped SAM records when converting the alignments to genePred.")
        else:
            qc_logger.info("Skipping aligning of sequences because GTF file was provided.")
            filter_gtf(isoforms, f'{corrGTF}.tmp', badstrandGTF, genome_dict)
            if not os.path.exists(corrSAM):
                qc_logger.info("Indels will be not calculated since you ran SQANTI3 without alignment step (SQANTI3 with gtf format as transcriptome input).")

            # GTF to FASTA
            if write_fasta:
                cmd = f"{GFFREAD_PROG} {corrGTF}.tmp -g {genome} -w {corrFASTA}"
                logFile = f"{outdir}/logs/gtf2fasta.log"
                run_command(cmd,qc_logger,logFile,description="Converting corrected GTF to FASTA")
            # Final step of normalizing the GTF
            cmd = f"{GFFREAD_PROG} {corrGTF}.tmp -T -o {corrGTF}"
            logFile= f"{outdir}/logs/normalize_gtf.log"
            run_command(cmd,qc_logger,logFile, description="converting SAM to GTF")
            try:
                os.remove(f'{corrGTF}.tmp')
            except OSError as e:
                qc_logger.error(f"Error removing temporary file: {e}")
                raise

def convert_sam_to_gtf(corrSAM: str, corrGTF: str, source: str, cpus: int, strand_source: str,
                       log_file: str) -> int:
    """
    Convert the primary alignments of the SAM into the corrected GTF: SAM to GFF3, then
    gffread -T. The GFF3 is written to the input pipe of gffread instead of a file. gffread
    reads it whole before writing the sorted GTF, so each block of the GFF3 is removed before
    the GTF is written and the two (each about as large as the SAM on millions of reads) do not
    take disk space at the same time. The GTF is the same as from a GFF3 file.

    :param corrSAM: SAM with the alignments
    :param corrGTF: GTF to write
    :param source: source column of the GFF3 (the name of the genome)
    :param cpus: processes that convert blocks of the SAM in parallel
    :param strand_source: "tag" or "flag" (see convert_sam_to_gff3)
    :param log_file: log of gffread
    :return: number of unmapped SAM records skipped
    :raises SystemExit: if gffread fails (KILLED_EXIT_CODE if it was killed out of memory)
    """
    os.makedirs(os.path.dirname(log_file), exist_ok=True)
    n_skipped = None
    with open(log_file, 'w') as log:
        gffread = subprocess.Popen([GFFREAD_PROG, '-', '-T', '-o', corrGTF], stdin=subprocess.PIPE,
                                   stdout=log, stderr=subprocess.STDOUT, encoding="utf-8")
        try:
            n_skipped = convert_sam_to_gff3(corrSAM, f'{corrGTF}.tmp', source=source, cpus=cpus,
                                            strand_source=strand_source, out=gffread.stdin)
            gffread.stdin.close()
        except BrokenPipeError:
            # gffread ended before reading the whole GFF3: its exit code is reported below
            qc_logger.error("gffread stopped reading the GFF3 converted from the SAM")
        returncode = gffread.wait()
    if returncode != 0 or n_skipped is None:
        qc_logger.error(f"Something went wrong during converting SAM to GTF (gffread exit code "
                        f"{returncode})")
        qc_logger.error(f"For more info, check {log_file}")
        sys.exit(KILLED_EXIT_CODE if killed_by_sigkill(returncode) else 1)

    return n_skipped

def needs_corrected_fasta(args) -> bool:
    """
    Whether the run writes the corrected FASTA. With --classification_only it is only written
    when Kallisto quantifies the short reads against it (--short_reads without --expression);
    a FASTA/FASTQ or BAM/SAM input always gives it, as the alignment is corrected with it.
    Without alignment_outputs (the QC of a sample in SQANTI-reads) it is never written.

    :param args: QC arguments
    :return: True if the corrected FASTA is written
    """
    result = (not args.classification_only
              or (args.short_reads is not None and args.expression is None))
    # SQANTI-reads keeps no corrected FASTA (alignment_outputs, set by qc_argparse)
    result = result and getattr(args, 'alignment_outputs', True)

    return result


def needs_corrected_gtf(args) -> bool:
    """
    Whether the corrected GTF is kept: by a chunk until the chunks are combined into the
    corrected GTF of the run, or by a run without chunks. Without alignment_outputs (the QC of
    a sample in SQANTI-reads, which takes the junction chains of the reads from the junction
    table) it is removed once its genePred is made, unless a later step reads it: the GFF with
    CDS (ORF prediction), IsoAnnot Lite or the TUSCO report.

    :param args: QC arguments
    :return: True if the corrected GTF is kept
    """
    result = (getattr(args, 'alignment_outputs', True) or args.include_ORF
              or getattr(args, 'isoAnnotLite', False) or bool(getattr(args, 'tusco', None)))

    return result


def filter_gtf(isoforms: str, corrGTF, badstrandGTF, genome_dict: Dict[str, str]) -> None:
    try:
        with open(corrGTF, 'w') as corrGTF_out, \
            open(isoforms, 'r') as isoforms_gtf, \
            open(badstrandGTF, 'w') as discard_gtf:
            for line in isoforms_gtf:
                process_gtf_line(line, genome_dict, corrGTF_out, discard_gtf)
    except IOError as e:
        qc_logger.error(f"Something went wrong processing GTF files: {e}")
        raise

def process_gtf_line(line: str, genome_dict: Dict[str, str], corrGTF_out: str, discard_gtf: str,logger=qc_logger):
    """
    Processes a single line from a GTF file, validating and categorizing it based on certain criteria.

    Args:
        line (str): A single line from a GTF file.
        genome_dict (Dict[str, str]): A dictionary containing genome reference data, where keys are chromosome names.
        corrGTF_out (str): Path to a file to write valid GTF lines with known strand information.
        discard_gtf (str): Path to a file to write GTF lines with unknown strand information.
    Raises:
        ValueError: If the chromosome in the GTF line is not found in the genome reference dictionary.

    Notes:
        - Lines starting with '#' are ignored.
        - Lines with fewer than 7 fields are considered malformed and skipped with a warning.
        - Lines with 'transcript/exon/mRNA/match/cDNA_match/match_part/CDS' feature types are further processed:
            - If the strand is unknown ('-' or '+'), the line is written to the discard_gtf file with a warning.
            - Otherwise, the line is written to the corrGTF_out file.
    """
    if line.startswith("#"):
        return

    fields = line.strip().split("\t")
    if len(fields) < 7:
        logger.warning(f"Skipping malformed GTF line: {line.strip()}")
        return

    chrom, feature_type, strand = fields[0], fields[2], fields[6]

    if chrom not in genome_dict:
        logger.error(f"GTF chromosome {chrom} not found in genome reference file.")
        raise ValueError()

    if feature_type in ('transcript', 'mRNA', 'exon', 'CDS', 'match', 'match_part', 'cDNA_match'):
        # Convert GFF3 alignment types and mRNA to standard GTF transcript/exon
        if feature_type in ('mRNA', 'match', 'cDNA_match'):
            fields[2] = 'transcript'
        elif feature_type == 'match_part':
            fields[2] = 'exon'
            
        line = "\t".join(fields) + "\n"
        
        if strand not in ['-', '+']:
            logger.warning(f"Discarding unknown strand feature: {line.strip()}")
            discard_gtf.write(line)
        else:
            corrGTF_out.write(line)

def predictORF(outdir, include_ORF, orf_input, corrFASTA, corrORF, psauron_thr, threads):
    # ORF generation
    qc_logger.info("**** Predicting ORF sequences...")

    td2_dir = os.path.join(os.path.abspath(outdir), "TD2")
    if not os.path.exists(td2_dir):
        os.makedirs(td2_dir)

    # TD2 output --> myQueryProteins object
    cdsDict = {}
    if not include_ORF:
        qc_logger.warning("Skipping ORF prediction because user requested it. All isoforms will be non-coding!")
    elif os.path.exists(corrORF):
        qc_logger.info(f"ORF file {corrORF} already exists. Using it.")
        cdsDict = parse_corrORF(corrORF)
    else:
        td2_output = run_td2(corrFASTA, orf_input, psauron_thr, threads)  # threads is not used in TD2.Predict
        # Modifying ORF sequences by removing sequence before ATG
        cdsDict = parse_TD2(corrORF,td2_output)
    if len(cdsDict) == 0:
        qc_logger.warning("All input isoforms were predicted as non-coding")

    return(cdsDict)


# Structural categories whose isoforms get a novel gene of their own
NOVEL_GENE_CATEGORIES = ("intergenic", "genic_intron")


def novel_gene_name(novel_gene_index: int, novel_gene_prefix: str | None = None) -> str:
    """
    Name of the novel gene number novel_gene_index.

    :param novel_gene_index: 1-based number of the novel gene, in output order
    :param novel_gene_prefix: optional prefix after "novelGene_"
    :return: the gene name
    """
    prefix = f'novelGene_{novel_gene_prefix}_' if novel_gene_prefix is not None else 'novelGene_'
    result = f'{prefix}{novel_gene_index}'

    return result


def rename_novel_genes(isoform_info,novel_gene_prefix=None,first_index=1):
    """
    Rename novel genes to be "novel_X" where X is a number, from first_index on (later
    batches of isoforms go on with the numbers of the earlier ones)
    """
    novel_gene_index= first_index
    for isoform_hit in isoform_info.values():
        if isoform_hit.structural_category in NOVEL_GENE_CATEGORIES:
            # Liz: I don't find it necessary to cluster these novel genes. They should already be always non-overlapping.
            isoform_hit.genes = [novel_gene_name(novel_gene_index, novel_gene_prefix)]
            isoform_hit.transcripts = ['novel']
            novel_gene_index += 1
    return isoform_info