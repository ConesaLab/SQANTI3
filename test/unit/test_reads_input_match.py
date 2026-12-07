"""
test_reads_input_match.py

Unit tests for the matching of design file accessions to input files in
SQANTI-reads (_matches_file_acc, _find_sample_file and their use in
get_method_runSQANTI3).

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-06
"""
import os
import sys
from types import SimpleNamespace

import pandas as pd
import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

import sqanti3_reads
from sqanti3_reads import _find_sample_file, _matches_file_acc


def _touch(directory, *names):
    """Create empty files with the given names inside directory."""
    for name in names:
        (directory / name).write_text("")


class TestMatchesFileAcc:
    """Test suite for _matches_file_acc."""

    @pytest.mark.parametrize("file_name, file_acc, extension, expected", [
        ("sample1.fastq", "sample1", ".fastq", True),
        ("sample10.fastq", "sample1", ".fastq", False),
        ("sample_A_pass.fastq", "sample_A", ".fastq", True),
        ("sample_A-pass.fastq", "sample_A", ".fastq", True),
        ("sample_AB.fastq", "sample_A", ".fastq", False),
        ("sample_A.fastq", "sample_", ".fastq", True),
        ("sample1.fastq.gz", "sample1", ".fastq", False),
        ("sample1.gtf", "sample1", ".g*f", True),
        ("sample1_corrected.gff", "sample1", ".g*f", True),
        ("sample1.fastq", "sample1", ".g*f", False),
        ("Sample1.fastq", "sample1", ".fastq", False),
        ("s[1].fastq", "s[1]", ".fastq", True),
        ("s1.fastq", "s[1]", ".fastq", False),
    ])
    def test_matches(self, file_name, file_acc, extension, expected):
        assert _matches_file_acc(file_name, file_acc, extension) is expected


class TestFindSampleFile:
    """Test suite for _find_sample_file."""

    def test_prefix_of_another_accession(self, tmp_path):
        # The old glob sample1*.fastq also matched sample10.fastq.
        _touch(tmp_path, "sample10.fastq", "sample1.fastq")
        accs = ["sample1", "sample10"]
        assert _find_sample_file(str(tmp_path), "sample1", ".fastq", accs) \
            == str(tmp_path / "sample1.fastq")
        assert _find_sample_file(str(tmp_path), "sample10", ".fastq", accs) \
            == str(tmp_path / "sample10.fastq")

    def test_prefix_not_in_design(self, tmp_path):
        # sample10 is not in the design, but its file is still not sample1's.
        _touch(tmp_path, "sample10.fastq")
        assert _find_sample_file(
            str(tmp_path), "sample1", ".fastq", ["sample1"]) is None

    def test_numeric_accessions(self, tmp_path):
        _touch(tmp_path, "10.fastq", "1.fastq")
        assert _find_sample_file(str(tmp_path), "1", ".fastq", ["1", "10"]) \
            == str(tmp_path / "1.fastq")

    def test_documented_suffix(self, tmp_path):
        # Example of the wiki: sample_A_pass.fastq with file_acc sample_A.
        _touch(tmp_path, "sample_A_pass.fastq")
        assert _find_sample_file(
            str(tmp_path), "sample_A", ".fastq", ["sample_A"]) \
            == str(tmp_path / "sample_A_pass.fastq")

    def test_longer_accession_in_design(self, tmp_path):
        _touch(tmp_path, "sample_A_rep2_pass.fastq", "sample_A_pass.fastq")
        accs = ["sample_A", "sample_A_rep2"]
        assert _find_sample_file(str(tmp_path), "sample_A", ".fastq", accs) \
            == str(tmp_path / "sample_A_pass.fastq")
        assert _find_sample_file(
            str(tmp_path), "sample_A_rep2", ".fastq", accs) \
            == str(tmp_path / "sample_A_rep2_pass.fastq")

    def test_ambiguous_match_stops(self, tmp_path):
        _touch(tmp_path, "sample1_run1.fastq", "sample1_run2.fastq")
        with pytest.raises(SystemExit):
            _find_sample_file(str(tmp_path), "sample1", ".fastq", ["sample1"])

    @pytest.mark.parametrize("name", ["sample1.fastq.gz", "sample1.fq",
                                      "sample1_pass.fq.gz"])
    def test_gzipped_and_fq_reads(self, tmp_path, name):
        _touch(tmp_path, name, "sample10.fastq.gz")
        assert _find_sample_file(
            str(tmp_path), "sample1", sqanti3_reads.FASTQ_EXTENSIONS,
            ["sample1", "sample10"]) == str(tmp_path / name)

    def test_plain_and_gzipped_reads_are_ambiguous(self, tmp_path):
        _touch(tmp_path, "sample1.fastq", "sample1.fastq.gz")
        with pytest.raises(SystemExit):
            _find_sample_file(str(tmp_path), "sample1",
                              sqanti3_reads.FASTQ_EXTENSIONS, ["sample1"])

    def test_directories_are_ignored(self, tmp_path):
        (tmp_path / "sample1.fastq").mkdir()
        assert _find_sample_file(
            str(tmp_path), "sample1", ".fastq", ["sample1"]) is None

    def test_missing_directory(self, tmp_path):
        assert _find_sample_file(
            str(tmp_path / "missing"), "sample1", ".fastq", ["sample1"]) is None


class TestGetMethodRunSqanti3:
    """The QC command of each sample uses that sample's own file."""

    def test_each_sample_gets_its_file(self, tmp_path, monkeypatch):
        raw = tmp_path / "raw"
        raw.mkdir()
        _touch(raw, "sample1.fastq", "sample10.fastq", "sample2.gtf")
        _touch(tmp_path, "genome.fa", "annotation.gtf")
        args = SimpleNamespace(
            sqanti_dirs=None, input_dir=str(raw), verbose=False,
            refFasta=str(tmp_path / "genome.fa"),
            refGTF=str(tmp_path / "annotation.gtf"),
            min_ref_len=0, aligner_choice="minimap2", strand_source="tag",
            cpus=1, OUTPUT=str(tmp_path / "out"), sites="ATAC,GCAG,GTAG",
            chunks=1, jobs=1, minimap2_preset="splice", minimap2_args="",
            minimap2_index=str(tmp_path / "genome.mmi"),
        )
        df = pd.DataFrame({"sampleID": ["S1", "S10", "S2"],
                           "file_acc": ["sample1", "sample10", "sample2"]})
        captured = []
        monkeypatch.setattr(sqanti3_reads, "sqantiqcPath", str(tmp_path),
                            raising=False)
        monkeypatch.setattr(sqanti3_reads, "_run_parallel",
                            lambda func, items, jobs: captured.extend(items))
        sqanti3_reads.get_method_runSQANTI3(args, df)
        isoforms = [cmd[cmd.index("--isoforms") + 1] for cmd in captured]
        assert isoforms == [str(raw / "sample1.fastq"),
                            str(raw / "sample10.fastq"),
                            str(raw / "sample2.gtf")]

    def test_aligned_reads_preferred_to_fastq(self, tmp_path, monkeypatch):
        raw = tmp_path / "raw"
        raw.mkdir()
        _touch(raw, "sample1.fastq", "sample1.bam", "sample1.bam.bai",
               "sample2_pass.sam", "sample3.fastq", "sample4_pass.fq.gz")
        _touch(tmp_path, "genome.fa", "annotation.gtf")
        args = SimpleNamespace(
            sqanti_dirs=None, input_dir=str(raw), verbose=False,
            refFasta=str(tmp_path / "genome.fa"),
            refGTF=str(tmp_path / "annotation.gtf"),
            min_ref_len=0, aligner_choice="minimap2", strand_source="flag",
            cpus=1, OUTPUT=str(tmp_path / "out"), sites="ATAC,GCAG,GTAG",
            chunks=1, jobs=1, minimap2_preset="splice", minimap2_args="",
            minimap2_index=str(tmp_path / "genome.mmi"),
        )
        df = pd.DataFrame({"sampleID": ["S1", "S2", "S3", "S4"],
                           "file_acc": ["sample1", "sample2", "sample3", "sample4"]})
        captured = []
        # The empty files have no header: take sample1.bam as aligned and sample2_pass.sam as
        # unaligned reads
        monkeypatch.setattr(sqanti3_reads, "_needs_alignment",
                            lambda reads_file: not reads_file.endswith(".bam"))
        monkeypatch.setattr(sqanti3_reads, "sqantiqcPath", str(tmp_path),
                            raising=False)
        monkeypatch.setattr(sqanti3_reads, "_run_parallel",
                            lambda func, items, jobs: captured.extend(items))
        sqanti3_reads.get_method_runSQANTI3(args, df)
        isoforms = [cmd[cmd.index("--isoforms") + 1] for cmd in captured]
        assert isoforms == [str(raw / "sample1.bam"),
                            str(raw / "sample2_pass.sam"),
                            str(raw / "sample3.fastq"),
                            str(raw / "sample4_pass.fq.gz")]
        # Only the fastq files get --fasta; every sample gets the strand source
        assert ["--fasta" in cmd for cmd in captured] == [False, False, True, True]
        assert all(cmd[cmd.index("--strand_source") + 1] == "flag"
                   for cmd in captured)
        # Only the samples that minimap2 aligns get the minimap2 options and index
        assert (["--minimap2_preset" in cmd for cmd in captured]
                == [False, True, True, True])
        assert (["--minimap2_index" in cmd for cmd in captured]
                == [False, True, True, True])
