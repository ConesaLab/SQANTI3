"""
test_minimap2_options.py

Unit tests for the minimap2 options of SQANTI3-QC and SQANTI-reads
(--minimap2_preset, --minimap2_args, --minimap2_index): command building,
reserved arguments, validation, how the wrapper passes them and the
genome index shared by the samples of SQANTI-reads.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-07
"""
import os
import sys
from types import SimpleNamespace

import pandas as pd
import pytest

from src.argparse_utils import qc_args_validation
from src.commands import get_aligner_command, minimap2_index_command, split_minimap2_args
from src.qc_argparse import qc_argparse
from src.reads_argparse import reads_argparser
from src.wrapper_utils import format_options

MAIN_PATH = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, MAIN_PATH)

import sqanti3_reads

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


### Shared minimap2 index (--minimap2_index) ###

def test_index_replaces_genome_in_command():
    cmd = minimap2_command(minimap2_index="/idx/genome.mmi")
    assert cmd == ("minimap2 -ax splice --secondary=no -C5 -uf -G 2000000 "
                   "-t 4 /idx/genome.mmi iso.fa > out.sam")


def test_index_command_uses_alignment_options():
    cmd = minimap2_index_command("splice:hq", "-ub -k 14", 8, "genome.fa", "genome.mmi")
    assert cmd == ["minimap2", "-x", "splice:hq", "--secondary=no", "-C5", "-uf", "-G", "2000000",
                   "-ub", "-k", "14", "-t", "8", "-d", "genome.mmi", "genome.fa"]


def test_missing_index_aborts_qc(tmp_path, caplog):
    with pytest.raises(SystemExit):
        validate(tmp_path, ISOFORMS_FASTQ, "--minimap2_index", str(tmp_path / "missing.mmi"))
    assert "missing.mmi not found" in caplog.text


def test_index_ignored_without_minimap2_alignment(tmp_path, caplog):
    validate(tmp_path, ISOFORMS_GTF, "--minimap2_index", str(tmp_path / "missing.mmi"))
    assert "--minimap2_index ignored" in caplog.text


def reads_args(tmp_path, minimap2_index: str | None = None) -> SimpleNamespace:
    """Build SQANTI-reads arguments for get_method_runSQANTI3.

    Args:
        tmp_path: pytest temporary directory, holding raw/ and the references.
        minimap2_index: Value of --minimap2_index.

    Returns:
        The arguments namespace.
    """
    result = SimpleNamespace(
        sqanti_dirs=None, input_dir=str(tmp_path / "raw"), verbose=False,
        refFasta=str(tmp_path / "genome.fa"), refGTF=str(tmp_path / "annotation.gtf"),
        min_ref_len=0, aligner_choice="minimap2", strand_source="tag", cpus=2,
        OUTPUT=str(tmp_path / "out"), sites="ATAC,GCAG,GTAG", chunks=1, jobs=2,
        minimap2_preset="splice:hq", minimap2_args="-ub", minimap2_index=minimap2_index)

    return result


def run_reads_qc(tmp_path, monkeypatch, samples: list[str],
                 minimap2_index: str | None = None) -> tuple[list, list, list]:
    """Run get_method_runSQANTI3 on FASTQ samples, faking minimap2 and SQANTI3-QC.

    Args:
        tmp_path: pytest temporary directory.
        monkeypatch: pytest monkeypatch fixture.
        samples: file_acc of the samples; each gets an empty FASTQ file.
        minimap2_index: Value of --minimap2_index.

    Returns:
        The minimap2 commands run, the QC commands run and, for each QC command, whether the
        index existed while the QC commands ran.
    """
    raw = tmp_path / "raw"
    raw.mkdir()
    for sample in samples:
        (raw / f"{sample}.fastq").write_text("")
    (tmp_path / "genome.fa").write_text("")
    (tmp_path / "annotation.gtf").write_text("")
    (tmp_path / "out").mkdir()
    minimap2_cmds = []
    qc_cmds = []
    index_present = []

    def fake_minimap2(cmd):
        minimap2_cmds.append(cmd)
        open(cmd[cmd.index("-d") + 1], "w").close()

    def fake_run_parallel(func, items, jobs):
        for cmd in items:
            qc_cmds.append(cmd)
            index_present.append("--minimap2_index" in cmd
                                 and os.path.isfile(cmd[cmd.index("--minimap2_index") + 1]))

    monkeypatch.setattr(sqanti3_reads.subprocess, "check_call", fake_minimap2)
    monkeypatch.setattr(sqanti3_reads, "_run_parallel", fake_run_parallel)
    df = pd.DataFrame({"sampleID": [s.upper() for s in samples], "file_acc": samples})
    sqanti3_reads.get_method_runSQANTI3(reads_args(tmp_path, minimap2_index), df)
    result = (minimap2_cmds, qc_cmds, index_present)

    return result


def test_index_built_once_shared_and_removed(tmp_path, monkeypatch):
    minimap2_cmds, qc_cmds, index_present = run_reads_qc(tmp_path, monkeypatch,
                                                         ["sampleA", "sampleB", "sampleC"])
    index = str(tmp_path / "out" / "genome.fa.splice_hq.mmi")
    assert minimap2_cmds == [minimap2_index_command("splice:hq", "-ub", 2,
                                                    str(tmp_path / "genome.fa"), index)]
    assert all(cmd[cmd.index("--minimap2_index") + 1] == index for cmd in qc_cmds)
    assert all(index_present) and len(qc_cmds) == 3
    assert not os.path.exists(index)


def test_single_sample_builds_no_index(tmp_path, monkeypatch):
    minimap2_cmds, qc_cmds, _ = run_reads_qc(tmp_path, monkeypatch, ["sampleA"])
    assert minimap2_cmds == []
    assert "--minimap2_index" not in qc_cmds[0]


def test_given_index_is_used_and_kept(tmp_path, monkeypatch):
    index = tmp_path / "prebuilt.mmi"
    index.write_text("")
    minimap2_cmds, qc_cmds, _ = run_reads_qc(tmp_path, monkeypatch, ["sampleA", "sampleB"],
                                             minimap2_index=str(index))
    assert minimap2_cmds == []
    assert all(cmd[cmd.index("--minimap2_index") + 1] == str(index) for cmd in qc_cmds)
    assert index.exists()
