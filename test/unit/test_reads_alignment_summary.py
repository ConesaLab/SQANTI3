"""
test_reads_alignment_summary.py

Unit tests for the alignment summary of SQANTI-reads: the gap-compressed
identity of one alignment, the summary table that the SQANTI3-QC of a
sample writes (and its sum over chunks), and the per-sample columns that
SQANTI-reads reads from it.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-09
"""
import os
import sys

import numpy as np
import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.helpers import (alignment_identity, combine_alignment_summaries,
                         summarize_alignments)
from src.utilities.sqanti_reads_plots import (ALIGNMENT_SUMMARY_COLS,
                                              _summarize_alignment)

# Header of the test SAM files
SAM_HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100000\n"

# Records of a small run: read1 aligned (identity 0.915 from NM), read2
# aligned with MAPQ 0 and a supplementary alignment, read3 unaligned, a
# secondary record of read1 (ignored) and read5 with =/X operations and no
# NM tag (identity 0.9)
SAM_RECORDS = [
    "read1\t0\tchr1\t100\t60\t10M2I5M100N20M3D10M\t*\t0\t0\t*\t*\tNM:i:7",
    "read2\t16\tchr1\t500\t0\t50M\t*\t0\t0\t*\t*\tNM:i:0",
    "read2\t2048\tchr1\t9000\t60\t30M\t*\t0\t0\t*\t*\tNM:i:0",
    "read3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*",
    "read1\t256\tchr1\t7000\t0\t45M\t*\t0\t0\t*\t*\tNM:i:3",
    "read5\t0\tchr1\t800\t60\t8=2X10=\t*\t0\t0\t*\t*",
]


def _write_sam(path, records: list[str]) -> str:
    """Write a SAM file with SAM_HEADER and the given records.

    Args:
        path: pathlib.Path of the file to write.
        records: SAM records, without newline.

    Returns:
        Path of the file, as a string.
    """
    path.write_text(SAM_HEADER + "".join(f"{r}\n" for r in records))
    result = str(path)

    return result


def _read_table(path: str) -> dict[tuple[str, str], int]:
    """Read an alignment summary table into a dictionary.

    Args:
        path: Path of the table.

    Returns:
        Reads per (measure, value).
    """
    with open(path) as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle][1:]
    result = {(measure, value): int(reads) for measure, value, reads in rows}

    return result


def test_identity_counts_each_gap_once():
    """An insertion or deletion counts once, whatever its length."""
    identity = alignment_identity("10M2I5M100N20M3D10M", "NM:i:7")
    assert identity == pytest.approx(1 - 4 / 47)


def test_identity_without_nm_uses_x_operations():
    """Without NM, the mismatches are the X operations of the CIGAR."""
    assert alignment_identity("8=2X10=", "") == pytest.approx(0.9)


def test_identity_without_nm_or_x_is_unknown():
    """With M operations and no NM tag, the mismatches are unknown."""
    assert alignment_identity("50M", "AS:i:50") is None


def test_summary_counts_reads(tmp_path):
    """The summary counts aligned, unaligned and chimeric reads."""
    sam = _write_sam(tmp_path / "run.sam", SAM_RECORDS)
    out = str(tmp_path / "run_alignment_summary.txt")
    summarize_alignments(sam, 1, out)
    table = _read_table(out)
    assert table[("reads", "all")] == 4
    assert table[("mapped", "all")] == 3
    assert table[("unmapped", "all")] == 1
    assert table[("supplementary", "all")] == 1
    assert table[("mapq", "0")] == 1
    assert table[("mapq", "60")] == 2
    assert table[("identity", "0.915")] == 1
    assert table[("identity", "0.900")] == 1
    assert table[("identity", "1.000")] == 1


def test_chunks_add_up_to_the_whole_run(tmp_path):
    """The summaries of two chunks add up to that of the whole run."""
    whole = str(tmp_path / "whole.txt")
    summarize_alignments(_write_sam(tmp_path / "all.sam", SAM_RECORDS), 1,
                         whole)
    chunk_a = str(tmp_path / "a.txt")
    chunk_b = str(tmp_path / "b.txt")
    summarize_alignments(_write_sam(tmp_path / "a.sam", SAM_RECORDS[:3]), 0,
                         chunk_a)
    summarize_alignments(_write_sam(tmp_path / "b.sam", SAM_RECORDS[3:]), 1,
                         chunk_b)
    combined = str(tmp_path / "combined.txt")
    combine_alignment_summaries([chunk_a, chunk_b], combined)
    with open(whole) as handle_whole, open(combined) as handle_combined:
        assert handle_whole.read() == handle_combined.read()


def test_sample_columns(tmp_path):
    """SQANTI-reads turns the table into percentages and a median."""
    out = str(tmp_path / "S1_alignment_summary.txt")
    summarize_alignments(_write_sam(tmp_path / "run.sam", SAM_RECORDS), 1, out)
    columns = _summarize_alignment(out)
    assert columns["input_reads"] == 4
    assert columns["aligned_reads"] == 3
    assert columns["perc_reads_unaligned"] == pytest.approx(25.0)
    assert columns["perc_reads_supplementary"] == pytest.approx(100 / 3)
    assert columns["perc_reads_mapq0"] == pytest.approx(100 / 3)
    assert columns["median_identity"] == pytest.approx(91.5)


def test_missing_summary_gives_nan(tmp_path):
    """A QC folder without the table (older SQANTI3) gives NaN columns."""
    columns = _summarize_alignment(str(tmp_path / "missing.txt"))
    assert list(columns) == ALIGNMENT_SUMMARY_COLS
    assert all(np.isnan(value) for value in columns.values())
