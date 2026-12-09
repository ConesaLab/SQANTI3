"""
test_reads_qc_only.py

Unit tests for the two-step use of SQANTI-reads: the arguments of
--qc_only, and the check of the SQANTI3-QC outputs in --sqanti_dirs
before they are gathered (check_sqanti_dirs and fill_design_table).

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-09
"""
import os
import subprocess
import sys
from types import SimpleNamespace

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

import sqanti3_reads

# Suffixes of the QC outputs that a sample needs in --sqanti_dirs
QC_SUFFIXES = ("_classification.txt", "_junctions.txt", "_corrected.gtf")


def _touch(directory, *names) -> None:
    """Create empty files with the given names inside directory.

    Args:
        directory: pathlib.Path of an existing directory.
        names: File names to create.
    """
    for name in names:
        (directory / name).write_text("")


def _qc_dir(sqanti_dirs, file_acc: str, sample_id: str,
            suffixes: tuple[str, ...] = QC_SUFFIXES) -> None:
    """Create the QC output folder of a sample with the given files.

    Args:
        sqanti_dirs: pathlib.Path of the --sqanti_dirs folder.
        file_acc: Folder of the sample.
        sample_id: Prefix of the files of the sample.
        suffixes: Suffixes of the files to create.
    """
    sample_dir = sqanti_dirs / file_acc
    sample_dir.mkdir(parents=True)
    _touch(sample_dir, *[f"{sample_id}{suffix}" for suffix in suffixes])


def _args(tmp_path, ref_fasta: str | None = None,
          skip_hash: bool = False) -> SimpleNamespace:
    """Build the SQANTI-reads arguments of a gathering run.

    Args:
        tmp_path: pathlib.Path with the sqanti_dirs and raw folders.
        ref_fasta: Reference genome, or None.
        skip_hash: Value of --skip_hash.

    Returns:
        Namespace with the arguments that fill_design_table reads.
    """
    design = tmp_path / "design.csv"
    design.write_text("sampleID,file_acc\nS1,acc1\nS2,acc2\nS3,acc3\n")
    result = SimpleNamespace(
        inDESIGN=str(design), sqanti_dirs=str(tmp_path / "sqanti_dirs"),
        input_dir=str(tmp_path / "raw"), OUTPUT=str(tmp_path / "out"),
        refFasta=ref_fasta, SKIPHASH=skip_hash, verbose=False,
    )

    return result


def _run_main(*arguments: str) -> subprocess.CompletedProcess:
    """Run sqanti3_reads.py with the given arguments.

    Args:
        arguments: Command-line arguments.

    Returns:
        The finished process, with its stderr as text.
    """
    result = subprocess.run(
        [sys.executable, os.path.join(main_path, "sqanti3_reads.py"),
         *arguments],
        cwd=main_path, capture_output=True, text=True)

    return result


class TestQcOnlyArguments:
    """--qc_only is refused with --sqanti_dirs and without a genome."""

    def test_qc_only_with_sqanti_dirs_fails(self, tmp_path):
        result = _run_main("--qc_only", "--sqanti_dirs", str(tmp_path),
                           "--refFasta", "genome.fa", "--refGTF", "ann.gtf",
                           "--design", "design.csv",
                           "--output", str(tmp_path / "out"))
        assert result.returncode != 0
        assert "use them in separate runs" in result.stderr
        assert not (tmp_path / "out").exists()

    def test_qc_only_without_genome_fails(self, tmp_path):
        result = _run_main("--qc_only", "--refGTF", "ann.gtf",
                           "--design", "design.csv",
                           "--output", str(tmp_path / "out"))
        assert result.returncode != 0
        assert "--qc_only needs the reference genome" in result.stderr


class TestCheckSqantiDirs:
    """The QC outputs of all the samples are checked before gathering."""

    @pytest.fixture(autouse=True)
    def _propagate_logs(self, monkeypatch):
        """Let caplog see the SQANTI-reads logger, which does not
        propagate to the root logger."""
        monkeypatch.setattr(sqanti3_reads.reads_logger, "propagate", True)

    def test_complete_samples_are_gathered(self, tmp_path):
        for i in (1, 2, 3):
            _qc_dir(tmp_path / "sqanti_dirs", f"acc{i}", f"S{i}")
        args = _args(tmp_path)
        df = sqanti3_reads.fill_design_table(args)
        assert df["junction_file"].tolist() == [
            f"{args.sqanti_dirs}/acc{i}/S{i}_junctions.txt" for i in (1, 2, 3)]

    def test_all_missing_samples_in_one_error(self, tmp_path, caplog):
        sqanti_dirs = tmp_path / "sqanti_dirs"
        _qc_dir(sqanti_dirs, "acc1", "S1")
        _qc_dir(sqanti_dirs, "acc2", "S2", ("_classification.txt",))
        with pytest.raises(SystemExit):
            sqanti3_reads.fill_design_table(_args(tmp_path))
        errors = [r.getMessage() for r in caplog.records
                  if r.levelname == "ERROR"]
        assert len(errors) == 1
        assert "S2 (folder acc2): S2_junctions.txt, S2_corrected.gtf" \
            in errors[0]
        assert "S3 (folder acc3): S3_classification.txt" in errors[0]
        assert "S1 (folder acc1)" not in errors[0]

    def test_missing_sample_with_reads_is_run(self, tmp_path):
        sqanti_dirs = tmp_path / "sqanti_dirs"
        _qc_dir(sqanti_dirs, "acc1", "S1")
        _qc_dir(sqanti_dirs, "acc2", "S2")
        (tmp_path / "raw").mkdir()
        _touch(tmp_path / "raw", "acc3.fastq")
        _touch(tmp_path, "genome.fa")
        args = _args(tmp_path, ref_fasta=str(tmp_path / "genome.fa"))
        df = sqanti3_reads.fill_design_table(args)
        # The junctions of the sample whose QC this run makes are in OUTPUT
        assert df["junction_file"].tolist() == [
            f"{args.sqanti_dirs}/acc1/S1_junctions.txt",
            f"{args.sqanti_dirs}/acc2/S2_junctions.txt",
            f"{args.OUTPUT}/acc3/S3_junctions.txt"]

    def test_reads_without_genome_are_not_enough(self, tmp_path, caplog):
        sqanti_dirs = tmp_path / "sqanti_dirs"
        _qc_dir(sqanti_dirs, "acc1", "S1")
        _qc_dir(sqanti_dirs, "acc2", "S2")
        (tmp_path / "raw").mkdir()
        _touch(tmp_path / "raw", "acc3.fastq")
        with pytest.raises(SystemExit):
            sqanti3_reads.fill_design_table(_args(tmp_path))
        assert "S3 (folder acc3)" in caplog.text

    def test_skip_hash_needs_reads_classification_only(self, tmp_path,
                                                       caplog):
        sqanti_dirs = tmp_path / "sqanti_dirs"
        hashed = ("_reads_classification.txt", "_junctions.txt")
        _qc_dir(sqanti_dirs, "acc1", "S1", hashed)
        _qc_dir(sqanti_dirs, "acc2", "S2", hashed)
        _qc_dir(sqanti_dirs, "acc3", "S3")
        (tmp_path / "raw").mkdir()
        _touch(tmp_path / "raw", "acc3.fastq")
        _touch(tmp_path, "genome.fa")
        args = _args(tmp_path, ref_fasta=str(tmp_path / "genome.fa"),
                     skip_hash=True)
        # With --skip_hash the QC of a sample cannot be run in the same run
        with pytest.raises(SystemExit):
            sqanti3_reads.fill_design_table(args)
        assert "S3 (folder acc3): S3_reads_classification.txt" in caplog.text
        assert "S1 (folder acc1)" not in caplog.text
