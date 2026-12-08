"""
BAM/SAM given as --isoforms: detection of aligned and unaligned reads, check against the genome,
unmapped report and split into chunks.
"""
import os
import shutil
from types import SimpleNamespace

import pysam
import pytest

from src.argparse_utils import qc_args_validation
from src.helpers import (check_alignment_genome, read_fasta_fastq, report_unmapped_isoforms,
                         use_aligned_isoforms)
from src.parallel import split_aligned_input, split_fasta_input
from src.qc_argparse import qc_argparse

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
GENOME = os.path.join(main_path, "test/test_data/genome/genome_test.fasta")
REF_GTF = os.path.join(main_path, "test/test_data/reference/test_reference.gtf")

GENOME_LENGTHS = {"chr1": 1000, "chr2": 500}

HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n"
# read1 is spliced with a ts tag, read2 is split (primary + supplementary), read3 is unmapped
RECORDS = ("read1\t0\tchr1\t11\t60\t20M100N20M\t*\t0\t0\t*\t*\tts:A:+\n"
           "read2\t16\tchr1\t300\t60\t30M10S\t*\t0\t0\t*\t*\n"
           "read2\t2048\tchr2\t50\t60\t30H10M\t*\t0\t0\t*\t*\n"
           "read3\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\t*\n")


# Unaligned reads (e.g. PacBio): no @SQ lines, every record with flag 4. readB has a secondary record
UNALIGNED = ("@HD\tVN:1.6\tSO:unknown\n@RG\tID:movie1\tPL:PACBIO\n"
             "readA\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t*\n"
             "readB\t4\t*\t0\t0\t*\t*\t0\t0\tGGGGCCCCAAAATTTT\t*\n"
             "readB\t260\t*\t0\t0\t*\t*\t0\t0\tGGGG\t*\n"
             "readC\t4\t*\t0\t0\t*\t*\t0\t0\tTTTTTTTT\t*\n")


def write_sam(path, text):
    path.write_text(text)
    return str(path)


def write_alignment(path, text):
    """Write a SAM text as SAM or, if path ends in .bam, as BAM."""
    sam = write_sam(path.with_suffix(".sam"), text)
    if path.suffix == ".bam":
        pysam.view("-b", "-o", str(path), sam, catch_stdout=False)
        os.remove(sam)
    return str(path)


### Detection of the input format ###

def validate(tmp_path, isoforms, *extra):
    args = qc_argparse().parse_args(["--isoforms", isoforms, "--refGTF", REF_GTF, "--refFasta", GENOME,
                                     "-d", str(tmp_path / "out"), *extra])
    return qc_args_validation(args)


@pytest.mark.parametrize("name", ["aln.bam", "aln.sam"])
def test_bam_and_sam_are_aligned_input(tmp_path, name):
    isoforms = write_alignment(tmp_path / name, HEADER)
    args = validate(tmp_path, isoforms)
    assert args.aligned and not args.fasta


@pytest.mark.parametrize("name", ["reads.bam", "reads.sam"])
def test_bam_and_sam_without_sq_are_unaligned_reads(tmp_path, name, caplog):
    isoforms = write_alignment(tmp_path / name, UNALIGNED)
    args = validate(tmp_path, isoforms)
    assert args.fasta and not args.aligned
    assert "taken as unaligned" in caplog.text


def test_unaligned_reads_with_duplicated_ids_abort(tmp_path):
    isoforms = write_alignment(tmp_path / "reads.bam", UNALIGNED + "readA\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\n")
    with pytest.raises(SystemExit):
        validate(tmp_path, isoforms)


def test_unreadable_bam_aborts(tmp_path, caplog):
    isoforms = tmp_path / "broken.bam"
    isoforms.write_text("not a BAM file")
    with pytest.raises(SystemExit):
        validate(tmp_path, str(isoforms))
    assert "cannot be read as a BAM/SAM file" in caplog.text


def test_fasta_and_aligner_ignored_with_aligned_input(tmp_path, caplog):
    isoforms = write_alignment(tmp_path / "aln.bam", HEADER)
    args = validate(tmp_path, isoforms, "--fasta", "--aligner_choice", "uLTRA")
    assert args.aligned and not args.fasta
    assert "--fasta is ignored" in caplog.text
    assert "--aligner_choice uLTRA is ignored" in caplog.text


def test_gtf_is_not_aligned_input(tmp_path):
    args = validate(tmp_path, REF_GTF)
    assert not args.aligned and not args.fasta


def test_fusion_needs_gtf(tmp_path):
    isoforms = write_alignment(tmp_path / "aln.bam", HEADER)
    with pytest.raises(SystemExit):
        validate(tmp_path, isoforms, "--is_fusion")


### Unaligned reads in a BAM/SAM file ###

@pytest.mark.parametrize("name", ["reads.bam", "reads.sam"])
def test_unaligned_reads_are_read_as_sequences(tmp_path, name):
    isoforms = write_alignment(tmp_path / name, UNALIGNED)
    assert list(read_fasta_fastq(isoforms)) == [("readA", "ACGTACGTAC"), ("readB", "GGGGCCCCAAAATTTT"),
                                                 ("readC", "TTTTTTTT")]


@pytest.mark.parametrize("name", ["reads.bam", "reads.sam"])
def test_unaligned_reads_give_their_qualities(tmp_path, name):
    with_qual = UNALIGNED.replace("ACGTACGTAC\t*", "ACGTACGTAC\tABCDEFGHIJ")
    isoforms = write_alignment(tmp_path / name, with_qual)
    assert list(read_fasta_fastq(isoforms, with_quality=True))[:2] == [
        ("readA", "ACGTACGTAC", "ABCDEFGHIJ"), ("readB", "GGGGCCCCAAAATTTT", None)]


def test_unaligned_reads_split_like_fastq(tmp_path):
    isoforms = write_alignment(tmp_path / "reads.bam", UNALIGNED)
    fastq = write_sam(tmp_path / "reads.fastq", "".join(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n"
                                                         for name, seq in read_fasta_fastq(isoforms)))
    from_bam = split_fasta_input(isoforms, str(tmp_path / "bam_splits"), 2)
    from_fastq = split_fasta_input(fastq, str(tmp_path / "fastq_splits"), 2)
    assert len(from_bam) == len(from_fastq) == 2
    for (_, bam_chunk), (_, fastq_chunk) in zip(from_bam, from_fastq):
        assert open(bam_chunk).read() == open(fastq_chunk).read()


### Check against the genome ###

def test_matching_genome_passes(tmp_path, caplog):
    sam = write_sam(tmp_path / "a.sam", HEADER + RECORDS)
    check_alignment_genome(sam, GENOME_LENGTHS, "tag")
    assert os.path.exists(sam)
    assert "strand tag" not in caplog.text


def test_header_sequence_missing_from_genome_without_reads_passes(tmp_path):
    # Alternative contigs of the BAM header that the genome lacks are fine while nothing aligns to them
    sam = write_sam(tmp_path / "a.sam", HEADER + "@SQ\tSN:chrUn_alt\tLN:42\n" + RECORDS)
    check_alignment_genome(sam, GENOME_LENGTHS, "tag")
    assert os.path.exists(sam)


def test_reads_on_sequence_missing_from_genome_abort(tmp_path, caplog):
    sam = write_sam(tmp_path / "a.sam", HEADER + "@SQ\tSN:chrUn_alt\tLN:42\n" + RECORDS
                    + "read4\t0\tchrUn_alt\t1\t60\t10M\t*\t0\t0\t*\t*\n")
    with pytest.raises(SystemExit):
        check_alignment_genome(sam, GENOME_LENGTHS, "tag")
    assert "missing from --refFasta: chrUn_alt" in caplog.text
    assert not os.path.exists(sam)


def test_length_mismatch_aborts(tmp_path, caplog):
    sam = write_sam(tmp_path / "a.sam", HEADER.replace("LN:500", "LN:501") + RECORDS)
    with pytest.raises(SystemExit):
        check_alignment_genome(sam, GENOME_LENGTHS, "tag")
    assert "chr2 (501 in the alignment, 500 in the genome)" in caplog.text
    assert not os.path.exists(sam)


@pytest.mark.parametrize("strand_source, warned", [("tag", True), ("flag", False)])
def test_warning_without_strand_tags(tmp_path, caplog, strand_source, warned):
    sam = write_sam(tmp_path / "a.sam", HEADER + RECORDS.replace("\tts:A:+", ""))
    check_alignment_genome(sam, GENOME_LENGTHS, strand_source)
    assert ("strand tag (ts or XS)" in caplog.text) == warned


def test_xs_tag_counts_as_strand_tag(tmp_path, caplog):
    sam = write_sam(tmp_path / "a.sam", HEADER + RECORDS.replace("\tts:A:+", "\tXS:A:-"))
    check_alignment_genome(sam, GENOME_LENGTHS, "tag")
    assert "strand tag" not in caplog.text


### Writing the input as SAM ###

@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools is required")
def test_bam_is_written_as_sam_with_names_unchanged(tmp_path):
    sam_in = write_sam(tmp_path / "in.sam", HEADER + RECORDS.replace("read1\t", "read1|extra\t"))
    bam = str(tmp_path / "in.bam")
    pysam.view("-b", "-o", bam, sam_in, catch_stdout=False)
    corr_sam = str(tmp_path / "test_corrected.sam")
    use_aligned_isoforms(corr_sam, 1, bam, GENOME_LENGTHS)
    records = [line for line in open(corr_sam) if not line.startswith("@")]
    assert [r.split("\t")[0] for r in records] == ["read1|extra", "read2", "read2", "read3"]


def test_existing_sam_is_reused(tmp_path):
    corr_sam = write_sam(tmp_path / "test_corrected.sam", "kept\n")
    use_aligned_isoforms(corr_sam, 1, "missing.bam", GENOME_LENGTHS)
    assert open(corr_sam).read() == "kept\n"


### Unmapped isoforms ###

def test_unmapped_from_flag_4_records(tmp_path):
    sam = write_sam(tmp_path / "a.sam", HEADER + RECORDS + "read5\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n")
    out = tmp_path / "unmapped.txt"
    assert report_unmapped_isoforms(None, sam, str(out)) == 2
    assert out.read_text() == "isoform\tlength\nread3\t8\nread5\tNA\n"


### Split into chunks ###

def test_split_keeps_records_of_a_read_together(tmp_path):
    records = "".join(f"r{i}\t0\tchr1\t{i + 1}\t60\t10M\t*\t0\t0\t*\t*\n"
                      f"r{i}\t2048\tchr2\t{i + 1}\t60\t10M\t*\t0\t0\t*\t*\n" for i in range(50))
    sam_in = write_sam(tmp_path / "in.sam", HEADER + records)
    split_root = tmp_path / "splits"
    split_root.mkdir()
    # The input SAM is already written as the SAM of the whole run, so samtools is not needed
    shutil.copy(sam_in, split_root / "test_corrected.sam")
    args = SimpleNamespace(isoforms=sam_in, output="test", chunks=4, cpus=1, refFasta=GENOME,
                           strand_source="tag")

    split_outs = split_aligned_input(args, str(split_root), genome_dict={})

    assert 1 < len(split_outs) <= 4
    names_by_chunk = []
    for chunk_dir, chunk_sam in split_outs:
        assert chunk_sam == os.path.join(chunk_dir, "test_corrected.sam")
        lines = open(chunk_sam).read().splitlines(keepends=True)
        assert "".join(lines[:3]) == HEADER
        names = [line.split("\t")[0] for line in lines[3:]]
        assert all(names.count(n) == 2 for n in names)
        names_by_chunk.append(set(names))
    assert sum(len(names) for names in names_by_chunk) == 50
    assert set.union(*names_by_chunk) == {f"r{i}" for i in range(50)}


def test_split_drops_empty_chunks(tmp_path):
    sam_in = write_sam(tmp_path / "in.sam", HEADER + "r0\t0\tchr1\t1\t60\t10M\t*\t0\t0\t*\t*\n")
    split_root = tmp_path / "splits"
    split_root.mkdir()
    shutil.copy(sam_in, split_root / "test_corrected.sam")
    args = SimpleNamespace(isoforms=sam_in, output="test", chunks=4, cpus=1, refFasta=GENOME,
                           strand_source="tag")
    assert len(split_aligned_input(args, str(split_root), genome_dict={})) == 1
