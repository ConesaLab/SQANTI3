"""
test_minimap2_options.py

Unit tests for the minimap2 options of SQANTI3-QC and SQANTI-reads
(--minimap2_preset, --minimap2_args): command building, reserved
arguments, validation and how the wrapper passes them.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-07
"""
import os

import pytest

from src.argparse_utils import qc_args_validation
from src.commands import get_aligner_command, split_minimap2_args
from src.qc_argparse import qc_argparse
from src.reads_argparse import reads_argparser
from src.wrapper_utils import format_options

MAIN_PATH = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
# Genome and annotation of the test data
GENOME = os.path.join(MAIN_PATH, "test/test_data/genome/genome_test.fasta")
REF_GTF = os.path.join(MAIN_PATH, "test/test_data/reference/test_reference.gtf")
# Isoforms given as sequences (aligned by QC) and as a GTF (not aligned)
ISOFORMS_FASTQ = os.path.join(MAIN_PATH, "test/test_data/isoforms/isoform_mock.fastq")
ISOFORMS_GTF = os.path.join(MAIN_PATH, "test/test_data/isoforms/test_isoforms.gtf")


def minimap2_command(**options: str) -> str:
    """Build the minimap2 alignment command with the given minimap2 options.

    Args:
        **options: minimap2_preset and minimap2_args for get_aligner_command.

    Returns:
        The shell command.
    """
    result = get_aligner_command("minimap2", "genome.fa", "iso.fa", "anno.gtf", "/out",
                                 "out.sam", 4, None, **options)

    return result


def validate(tmp_path, isoforms: str, *extra: str):
    """Parse and validate SQANTI3-QC arguments.

    Args:
        tmp_path: pytest temporary directory, used as output directory.
        isoforms: Input isoforms.
        *extra: Further command-line arguments.

    Returns:
        The validated argparse namespace.
    """
    args = qc_argparse().parse_args(["--isoforms", isoforms, "--refGTF", REF_GTF,
                                     "--refFasta", GENOME, "-d", str(tmp_path / "out"),
                                     *extra])
    result = qc_args_validation(args)

    return result


def test_default_command_is_unchanged():
    assert minimap2_command() == ("minimap2 -ax splice --secondary=no -C5 -uf -G 2000000 "
                                  "-t 4 genome.fa iso.fa > out.sam")


def test_preset_and_extra_args():
    cmd = minimap2_command(minimap2_preset="splice:hq",
                           minimap2_args="-ub --junc-bed 'my introns.bed'")
    # The extra arguments go after the defaults, so -ub replaces -uf
    assert cmd == ("minimap2 -ax splice:hq --secondary=no -C5 -uf -G 2000000 -ub --junc-bed "
                   "'my introns.bed' -t 4 genome.fa iso.fa > out.sam")


@pytest.mark.parametrize("minimap2_args", ["-t 8", "-t8", "-x splice", "-d idx.mmi",
                                           "-o out.sam", "-c", "--paf-no-hit", "-ub -xsplice"])
def test_reserved_args_rejected(minimap2_args):
    with pytest.raises(ValueError, match="cannot hold"):
        split_minimap2_args(minimap2_args)


@pytest.mark.parametrize("minimap2_args, expected", [
    ("", []),
    ("-ub", ["-ub"]),
    ("--junc-bed introns.bed -C9 -G 500k", ["--junc-bed", "introns.bed", "-C9", "-G", "500k"]),
])
def test_allowed_args_split(minimap2_args, expected):
    assert split_minimap2_args(minimap2_args) == expected


def test_unbalanced_quotes_rejected():
    with pytest.raises(ValueError):
        split_minimap2_args("--junc-bed 'introns.bed")


def test_args_starting_with_dash_parse_with_equals():
    args = qc_argparse().parse_args(["--isoforms", "x", "--refGTF", "y", "--refFasta", "z",
                                     "--minimap2_args=-ub"])
    reads_args = reads_argparser().parse_args(["--refGTF", "y", "-de", "design.csv",
                                               "--minimap2_args=-ub"])
    assert args.minimap2_args == "-ub" and reads_args.minimap2_args == "-ub"


def test_reserved_args_abort_qc(tmp_path, caplog):
    with pytest.raises(SystemExit):
        validate(tmp_path, ISOFORMS_FASTQ, "--minimap2_args=-t 8")
    assert "cannot hold -t" in caplog.text


def test_options_used_when_minimap2_aligns(tmp_path, caplog):
    args = validate(tmp_path, ISOFORMS_FASTQ, "--minimap2_preset", "splice:hq",
                    "--minimap2_args=-ub")
    assert args.fasta
    assert "ignored" not in caplog.text


def test_options_ignored_without_minimap2_alignment(tmp_path, caplog):
    validate(tmp_path, ISOFORMS_GTF, "--minimap2_preset", "splice:hq", "--minimap2_args=-ub")
    assert ("--minimap2_preset, --minimap2_args ignored: the input isoforms are not aligned "
            "with minimap2") in caplog.text


def test_wrapper_quotes_values_starting_with_dash():
    options = {"minimap2_args": "-ub --junc-bed introns.bed", "cpus": 4, "fasta": True,
               "gmap_index": "", "genename": False}
    assert format_options(options) == ("--minimap2_args='-ub --junc-bed introns.bed' "
                                       "--cpus 4 --fasta")
