"""
test_qc_parquet.py

Unit tests for write_table_parquet: pandas reads the Parquet table with the
columns, types and missing values it reads from the text (integers with
missing values, columns without values, booleans, types that change from
one block of text to the next, quoted values, CRLF line ends, a table
without rows), and each row group holds one run of one chromosome. The
missing text values are None in Parquet and NaN in the text. Also checks
that write_junction_parquet writes, from the junction tables of the chunks,
the Parquet table of the text that write_junction_output writes.

Version: 1.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-10
"""

import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src import qc_output  # noqa: E402
from src.qc_output import (write_junction_output,  # noqa: E402
                           write_junction_parquet, write_table_parquet)

# Chromosome of each row: chr1 comes back after chr2, as in a table written
# chunk by chunk.
CHROMS = ["chr1"] * 5 + ["chr2"] * 4 + ["chr1"] * 3 + ["chrM"] * 2
# Header of the test tables.
HEADER = ["isoform", "chrom", "start", "ref_length", "int_then_float",
          "no_values", "flag", "flag_na", "text", "ratio"]


def _table_lines() -> list[list[str]]:
    """Rows of a SQANTI3-like table, as text fields.

    Returns:
        One list of fields per row, in HEADER order.
    """
    n_rows = len(CHROMS)
    result = []
    for i, chrom in enumerate(CHROMS):
        result.append([
            f"PB.{i}.1", chrom, str(100 * i + 1),
            # Missing only in the last rows, after the first blocks
            "NA" if i > n_rows - 3 else str(2000 + i),
            # Integers first, a decimal number at the end
            "1.5" if i == n_rows - 1 else str(i),
            "NA" if i % 2 else "",
            "TRUE" if i % 3 else "FALSE",
            "NA" if i == 4 else ("True" if i % 2 else "False"),
            ["novel", "NA", '"quoted"', "", "n/a", "None"][i % 6],
            f"{i / 7:.6f}"])

    return result


def _read_parquet(path: str) -> pd.DataFrame:
    """Read a Parquet table with NaN, as read_csv gives, for missing text.

    Args:
        path: Parquet file.

    Returns:
        The table.
    """
    result = pd.read_parquet(path)
    for col in result.columns[result.dtypes == object]:
        values = result[col].to_numpy(copy=True)
        values[pd.isna(values)] = np.nan
        result[col] = values

    return result


def _write_text(path: str, rows: list[list[str]], line_end: str) -> None:
    """Write HEADER and rows as a tab-separated table.

    Args:
        path: File to write.
        rows: Rows of text fields.
        line_end: Line terminator ("\\n" or "\\r\\n").
    """
    with open(path, "w", newline="") as handle:
        for fields in [HEADER] + rows:
            handle.write("\t".join(fields) + line_end)


@pytest.mark.parametrize("block_bytes", [64 << 20, 200])
@pytest.mark.parametrize("line_end", ["\n", "\r\n"])
def test_same_as_text(tmp_path, monkeypatch, block_bytes, line_end):
    monkeypatch.setattr(qc_output, "PARQUET_BLOCK_BYTES", block_bytes)
    txt = str(tmp_path / "S1_classification.txt")
    parquet = str(tmp_path / "S1_classification.parquet")
    _write_text(txt, _table_lines(), line_end)

    write_table_parquet(txt, parquet)

    pd.testing.assert_frame_equal(_read_parquet(parquet),
                                  pd.read_csv(txt, sep="\t"))


@pytest.mark.parametrize("row_group_rows", [1 << 20, 2])
def test_row_groups_hold_one_chromosome_run(tmp_path, monkeypatch,
                                            row_group_rows):
    monkeypatch.setattr(qc_output, "PARQUET_BLOCK_BYTES", 200)
    monkeypatch.setattr(qc_output, "PARQUET_ROW_GROUP_ROWS", row_group_rows)
    txt = str(tmp_path / "S1_junctions.txt")
    parquet = str(tmp_path / "S1_junctions.parquet")
    _write_text(txt, _table_lines(), "\r\n")

    write_table_parquet(txt, parquet)

    handle = pq.ParquetFile(parquet)
    group_chroms = []
    for i in range(handle.num_row_groups):
        chroms = handle.read_row_group(i, columns=["chrom"]).column(0)
        assert len(set(chroms.to_pylist())) == 1
        assert len(chroms) <= row_group_rows
        group_chroms.append(chroms[0].as_py())
    runs = [c for i, c in enumerate(CHROMS) if i == 0 or c != CHROMS[i - 1]]
    merged = [c for i, c in enumerate(group_chroms)
              if i == 0 or c != group_chroms[i - 1]]
    assert merged == runs


def test_table_without_rows(tmp_path):
    txt = str(tmp_path / "S1_junctions.txt")
    parquet = str(tmp_path / "S1_junctions.parquet")
    _write_text(txt, [], "\n")

    write_table_parquet(txt, parquet)

    pd.testing.assert_frame_equal(_read_parquet(parquet),
                                  pd.read_csv(txt, sep="\t"))


# Header of the junction tables of the chunks, as the classification writes
# them (RTS_junction is filled in when the junctions are written)
JUNCTION_HEADER = ["isoform", "chrom", "strand", "junction_number",
                   "genomic_start_coord", "genomic_end_coord",
                   "junction_category", "diff_to_Ref_start_site",
                   "RTS_junction", "canonical"]


def _junction_chunks(tmp_path) -> tuple[list[str], dict]:
    """Write the junction tables of three chunks, one with only its header.

    Args:
        tmp_path: pytest temporary folder.

    Returns:
        The table paths and the RT-switching junctions of their reads.
    """
    chunk_rows = [
        [["PB.1.1", "chr1", "+", "junction_1", "101", "199", "known", "0",
          "", "canonical"],
         ["PB.1.1", "chr1", "+", "junction_2", "301", "399", "novel", "NA",
          "", "non_canonical"],
         ["PB.2.1", "chr2", "-", "junction_1", "11", "19", "known", "-3",
          "", '"quoted"']],
        [],
        [["PB.3.1", "chr1", "+", "junction_1", "501", "599", "known", "2",
          "", "canonical"],
         ["PB.4.1", "chrM", "+", "junction_1", "51", "59", "novel", "NA",
          "", "canonical"]],
    ]
    paths = []
    for i, rows in enumerate(chunk_rows):
        path = str(tmp_path / f"chunk{i}_junctions.txt_tmp")
        with open(path, "w") as out:
            out.write("\t".join(JUNCTION_HEADER) + "\n")
            for row in rows:
                out.write("\t".join(row) + "\n")
        paths.append(path)
    rts_info = {"PB.1.1": ["junction_2"], "PB.3.1": ["junction_1"],
                "PB.9.1": ["junction_1"]}

    return paths, rts_info


# 256 bytes: several blocks per table, each longer than the header line
@pytest.mark.parametrize("block_bytes", [64 << 20, 256])
def test_junction_parquet_same_as_text(tmp_path, monkeypatch, block_bytes):
    monkeypatch.setattr(qc_output, "PARQUET_BLOCK_BYTES", block_bytes)
    paths, rts_info = _junction_chunks(tmp_path)
    text = str(tmp_path / "S1_junctions.txt")
    write_junction_output(text, rts_info, JUNCTION_HEADER, paths)
    expected = str(tmp_path / "expected.parquet")
    write_table_parquet(text, expected)
    result = str(tmp_path / "S1_junctions.parquet")
    write_junction_parquet(result, rts_info, JUNCTION_HEADER, paths,
                           remove_tables=True)

    assert pq.read_schema(result) == pq.read_schema(expected)
    pd.testing.assert_frame_equal(_read_parquet(result),
                                  _read_parquet(expected))
    assert _read_parquet(result)["RTS_junction"].tolist() == [
        False, True, False, True, False]
    assert not any(os.path.exists(path) for path in paths)


def test_junction_parquet_without_rows(tmp_path):
    path = str(tmp_path / "S1_junctions.txt_tmp")
    with open(path, "w") as out:
        out.write("\t".join(JUNCTION_HEADER) + "\n")
    text = str(tmp_path / "S1_junctions.txt")
    write_junction_output(text, {}, JUNCTION_HEADER, [path])
    expected = str(tmp_path / "expected.parquet")
    write_table_parquet(text, expected)
    result = str(tmp_path / "S1_junctions.parquet")
    write_junction_parquet(result, {}, JUNCTION_HEADER, [path])

    assert pq.read_schema(result) == pq.read_schema(expected)
    assert pq.read_metadata(result).num_rows == 0
