"""
test_sam_to_gff3.py

Unit tests for the SAM to GFF3 converter (convert_sam_to_gff3), its
parallel blocks, its output to a stream and through gffread to GTF
(convert_sam_to_gtf), the strand of each transcript (transcript_strand) and the
strand used by err_correct.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-06
"""
import os
import shutil
import subprocess
import sys
from collections import Counter

import pytest
from BCBio import GFF as BCBio_GFF
from Bio import SeqIO
from Bio.Seq import Seq

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.utilities.cupcake.io.BioReaders import (
    GMAPSAMReader,
    GMAPSAMRecord,
    transcript_strand,
)
from src import commands, helpers
from src.utilities.cupcake.sequence import sam_to_gff3
from src.utilities.cupcake.sequence.err_correct_w_genome import err_correct

GENOME = os.path.join(main_path, "test/test_data/genome/genome_test.fasta")

# Records cover: plain, reverse, deletion, insertion, clipping, =/X,
# several introns, secondary and supplementary alignments, unmapped reads,
# repeated names, names that must be escaped, and XS/ts strand tags.
SAM_RECORDS = [
    "r1\t0\tchr22\t20000001\t60\t100M500N100M100S\t*\t0\t0\t*\t*\tts:A:+",
    "r2\t16\tchr22\t30000001\t60\t70M1D80M\t*\t0\t0\t*\t*",
    "r3\t0\tchr22\t30500001\t60\t10S50M2I48M300N20=1X29=5H\t*\t0\t0\t*\t*",
    "r1\t2048\tchr22\t40000001\t60\t200H50M2I48M\t*\t0\t0\t*\t*",
    "r1\t256\tchr22\t45000001\t0\t100M200S\t*\t0\t0\t*\t*",
    "u1\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
    "r2\t0\tchr22\t31000001\t60\t50M100N50M200N50M\t*\t0\t0\t*\t*",
    "r2\t16\tchr22\t32000001\t60\t80M\t*\t0\t0\t*\t*",
    "odd;name=x%\t0\tchr22\t33000001\t60\t60M40N60M\t*\t0\t0\t*\t*",
    "g1\t0\tchr22\t34000001\t60\t60M40N60M\t*\t0\t0\t*\t*\tXS:A:-",
    "g2\t16\tchr22\t35000001\t60\t60M40N60M\t*\t0\t0\t*\t*\tXS:A:?",
]
SAM_HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr22\tLN:50818468\n"
# Records whose order or exons gffread changes: a chromosome seen before
# chr22, equal starts (sorted by end, then by ID as strcmp, with escaped IDs
# compared as written), zero-length exons (gffread swaps their coordinates)
# and exons that touch (merged).
GENEPRED_RECORDS = [
    "m1\t0\tchrM\t101\t60\t50M\t*\t0\t0\t*\t*",
    "tie_b\t0\tchr22\t50000001\t60\t100M\t*\t0\t0\t*\t*",
    "tie_a\t16\tchr22\t50000001\t60\t100M\t*\t0\t0\t*\t*",
    "tie_c\t0\tchr22\t50000001\t60\t90M\t*\t0\t0\t*\t*",
    "Tie\t0\tchr22\t50000001\t60\t100M\t*\t0\t0\t*\t*",
    "q[\t0\tchr22\t50000001\t60\t100M\t*\t0\t0\t*\t*",
    "q-\t0\tchr22\t50000001\t60\t100M\t*\t0\t0\t*\t*",
    "z0\t0\tchr22\t60000001\t60\t5S10N20M\t*\t0\t0\t*\t*",
    "zm\t0\tchr22\t60001001\t60\t10M5N5N10M\t*\t0\t0\t*\t*",
    "a0\t0\tchr22\t60002001\t60\t10M0N10M1N10M\t*\t0\t0\t*\t*",
    "c1\t0\tchr1\t1001\t60\t30M\t*\t0\t0\t*\t*",
]


def _write_sam(path, records):
    """Write a SAM file with the test header and the given records."""
    path.write_text(SAM_HEADER + "\n".join(records) + "\n")
    return str(path)


def _bcbio_gff3(sam_file, out_file):
    """Convert with the previous BCBio-based code, as the reference."""
    skipped = Counter()
    with open(out_file, "w") as f:
        reader = GMAPSAMReader(sam_file, True, skip_non_primary=True)
        BCBio_GFF.write(sam_to_gff3.mapped_gff3_recs(reader, "test", skipped, Counter()), f)
    return skipped["unmapped"]


class TestTranscriptStrand:
    """Test suite for transcript_strand."""

    @pytest.mark.parametrize("flag, ts, xs, source, expected", [
        ("+", None, None, "tag", "+"),
        ("-", None, None, "tag", "-"),
        ("+", "+", None, "tag", "+"),
        ("-", "+", None, "tag", "-"),
        ("+", "-", None, "tag", "-"),   # ts is relative to the read
        ("-", "-", None, "tag", "+"),
        ("+", "?", None, "tag", "+"),   # ambiguous ts: back to the flag
        ("+", None, "-", "tag", "-"),   # XS is absolute
        ("-", None, "+", "tag", "+"),
        ("-", None, "?", "tag", "-"),
        ("+", "-", "+", "tag", "-"),    # ts takes precedence over XS
        ("+", "-", None, "flag", "+"),
        ("-", None, "+", "flag", "-"),
    ])
    def test_strand(self, flag, ts, xs, source, expected):
        assert transcript_strand(flag, ts, xs, source) == expected


class TestCigarExons:
    """_cigar_exons gives the same segments as GMAPSAMRecord.parse_cigar."""

    @pytest.mark.parametrize("cigar", [
        "100M", "100M500N100M100S", "70M1D80M", "10S50M2I48M300N20=1X29=5H",
        "50M100N50M200N50M", "5S20M3D10M1000N2I30M7H", "100M0N50M",
    ])
    def test_same_as_parse_cigar(self, cigar):
        record = GMAPSAMRecord(None)
        expected = [tuple(seg) for seg in record.parse_cigar(cigar, 999)]
        assert sam_to_gff3._cigar_exons(cigar, 999) == expected

    def test_padding_is_rejected(self):
        with pytest.raises(ValueError):
            sam_to_gff3._cigar_exons("10M2P10M", 0)


class TestConvertSamToGff3:
    """The new converter writes the same GFF3 as the BCBio-based one."""

    def test_identical_to_bcbio(self, tmp_path):
        sam = _write_sam(tmp_path / "in.sam", SAM_RECORDS)
        ref = tmp_path / "ref.gff3"
        new = tmp_path / "new.gff3"
        assert sam_to_gff3.convert_sam_to_gff3(sam, str(new), source="test") \
            == _bcbio_gff3(sam, str(ref)) == 1
        assert new.read_text() == ref.read_text()
        assert "ID=r2_dup2;" in new.read_text()
        assert "ID=odd%3Bname%3Dx%25;" in new.read_text()

    def test_blocks_give_the_same_output(self, tmp_path, monkeypatch):
        # Many copies of the records so that every block gets some, and
        # blocks whose limits fall in the middle of a line.
        sam = _write_sam(tmp_path / "in.sam", SAM_RECORDS * 50)
        one = tmp_path / "one.gff3"
        sam_to_gff3.convert_sam_to_gff3(sam, str(one), source="test", cpus=1)
        monkeypatch.setattr(sam_to_gff3, "_MIN_PARALLEL_BYTES", 0)
        for cpus in (2, 3, 7):
            many = tmp_path / f"many_{cpus}.gff3"
            n_unmapped = sam_to_gff3.convert_sam_to_gff3(
                sam, str(many), source="test", cpus=cpus)
            assert n_unmapped == 50
            assert many.read_text() == one.read_text()
        assert not [f for f in os.listdir(tmp_path) if ".part" in f]

    def test_ts_tag_flips_the_strand(self, tmp_path):
        sam = _write_sam(tmp_path / "in.sam", [
            "t1\t16\tchr22\t20000001\t60\t100M500N100M\t*\t0\t0\t*\t*\tts:A:-"])
        tag = tmp_path / "tag.gff3"
        flag = tmp_path / "flag.gff3"
        sam_to_gff3.convert_sam_to_gff3(sam, str(tag), source="test", strand_source="tag")
        sam_to_gff3.convert_sam_to_gff3(sam, str(flag), source="test", strand_source="flag")
        assert {line.split("\t")[6] for line in tag.read_text().splitlines()[1:]
                if not line.startswith("#")} == {"+"}
        assert {line.split("\t")[6] for line in flag.read_text().splitlines()[1:]
                if not line.startswith("#")} == {"-"}

    def test_stream_gives_the_same_output(self, tmp_path):
        sam = _write_sam(tmp_path / "in.sam", SAM_RECORDS)
        to_file = tmp_path / "file.gff3"
        to_stream = tmp_path / "stream.gff3"
        sam_to_gff3.convert_sam_to_gff3(sam, str(to_file), source="test")
        with open(to_stream, "w") as out:
            assert sam_to_gff3.convert_sam_to_gff3(
                sam, str(tmp_path / "blocks.gff3"), source="test", out=out) == 1
        assert to_stream.read_text() == to_file.read_text()
        assert not (tmp_path / "blocks.gff3").exists()
        assert not [f for f in os.listdir(tmp_path) if ".part" in f]

    @pytest.mark.skipif(shutil.which("gffread") is None, reason="needs gffread")
    def test_gtf_through_pipe_as_from_file(self, tmp_path):
        sam = _write_sam(tmp_path / "in.sam", SAM_RECORDS * 3)
        gff3 = tmp_path / "in.gff3"
        sam_to_gff3.convert_sam_to_gff3(sam, str(gff3), source="test")
        from_file = tmp_path / "from_file.gtf"
        subprocess.run(["gffread", str(gff3), "-T", "-o", str(from_file)], check=True)
        through_pipe = tmp_path / "through_pipe.gtf"
        n_unmapped = helpers.convert_sam_to_gtf(
            sam, str(through_pipe), "test", 2, "tag", str(tmp_path / "logs/gffread.log"))
        assert n_unmapped == 3
        assert through_pipe.read_bytes() == from_file.read_bytes()
        assert sorted(os.listdir(tmp_path)) == [
            "from_file.gtf", "in.gff3", "in.sam", "logs", "through_pipe.gtf"]

    def test_empty_input(self, tmp_path):
        sam = tmp_path / "empty.sam"
        sam.write_text(SAM_HEADER)
        out = tmp_path / "out.gff3"
        assert sam_to_gff3.convert_sam_to_gff3(str(sam), str(out), source="test") == 0
        assert out.read_text() == "##gff-version 3\n"


class TestConvertSamToGenePred:
    """The genePred written from the SAM is the one gffread and
    gtfToGenePred make of the GTF."""

    @pytest.mark.skipif(shutil.which("gffread") is None, reason="needs gffread")
    def test_same_as_from_gffread(self, tmp_path, monkeypatch):
        # Repeated names give _dup2 to _dup12, which strcmp sorts as text
        sam = _write_sam(tmp_path / "in.sam", GENEPRED_RECORDS + SAM_RECORDS * 12)
        gtf = tmp_path / "in.gtf"
        helpers.convert_sam_to_gtf(sam, str(gtf), "test", 1, "tag",
                                   str(tmp_path / "logs/gffread.log"))
        expected = commands.GTF_to_genePred(str(gtf))
        monkeypatch.setattr(sam_to_gff3, "_MIN_PARALLEL_BYTES", 0)
        for cpus in (1, 3):
            out = tmp_path / f"direct_{cpus}.genePred"
            assert sam_to_gff3.convert_sam_to_genepred(sam, str(out), cpus, "tag") == 12
            assert out.read_bytes() == open(expected, "rb").read()
        assert not [f for f in os.listdir(tmp_path) if ".part" in f or f.endswith(".tmp")]

    def test_empty_input(self, tmp_path):
        sam = tmp_path / "empty.sam"
        sam.write_text(SAM_HEADER)
        out = tmp_path / "out.genePred"
        assert sam_to_gff3.convert_sam_to_genepred(str(sam), str(out)) == 0
        assert out.read_bytes() == b""


class TestErrCorrectStrand:
    """err_correct orients the corrected sequence like the GTF."""

    def test_ts_minus_gives_reverse_complement(self, tmp_path):
        genome = {r.id: r for r in SeqIO.parse(GENOME, "fasta")}
        chrom = next(iter(genome))
        sam = tmp_path / "in.sam"
        sam.write_text(f"@SQ\tSN:{chrom}\tLN:{len(genome[chrom])}\n"
                       f"t1\t0\t{chrom}\t1001\t60\t50M100N50M\t*\t0\t0\t*\t*\tts:A:-\n")
        seqs = {}
        for source in ("tag", "flag"):
            out = tmp_path / f"{source}.fasta"
            err_correct(GENOME, str(sam), str(out), genome_dict=genome,
                        strand_source=source)
            seqs[source] = str(next(SeqIO.parse(str(out), "fasta")).seq)
        assert seqs["tag"] == str(Seq(seqs["flag"]).reverse_complement())
