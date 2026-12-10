"""
test_reads_parquet.py

Unit tests for the Parquet tables of SQANTI-reads (--parquet). Each table
read from Parquet must give what its text gives: the junction chains built
from a junction table in Parquet are those of the awk program, the UJC step
reads a classification in Parquet as its text, the reads classification
written from one is the text one, the tables stage loads the classification
and the junctions (one chromosome at a time) with the same values, types and
index, and the summary tables written in Parquet read as their CSV.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-10
"""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

import sqanti3_reads
from sqanti3_reads import (_build_ujc_chains, _missing_qc_outputs,
                           _read_ujc_chains, _write_parquet_ujc_chains,
                           existing_table, make_UJC_hash)
from src.qc_output import write_table_parquet
from src.utilities import sqanti_reads_plots
from src.utilities.sqanti_reads_plots import (_junction_blocks,
                                              _write_summary_parquet,
                                              load_sqanti_file)

# Columns of the classification up to associated_transcript, as SQANTI3-QC
# writes them, and some later ones the tables stage reads
CLASS_COLUMNS = ["isoform", "chrom", "start", "end", "strand", "length",
                 "exons", "structural_category", "subcategory", "FSM_class",
                 "associated_gene", "associated_transcript", "ref_length",
                 "RTS_stage", "polyA_motif_found", "ratio_TSS"]
# Columns of the junction table that the UJC step and the tables stage read
JUNCTION_COLUMNS = ["isoform", "chrom", "strand", "junction_number",
                    "genomic_start_coord", "genomic_end_coord",
                    "junction_category", "diff_to_Ref_start_site",
                    "diff_to_Ref_end_site", "canonical",
                    "total_coverage_unique"]
# Types the tables stage gives to the columns it loads (as in
# sqanti_reads_plots.main)
CLASS_DTYPES = {"isoform": "string", "chrom": "string", "strand": "string",
                "exons": "Int64", "associated_gene": "string",
                "associated_transcript": "string",
                "structural_category": "string", "subcategory": "string",
                "length": "Int64", "RTS_stage": "boolean",
                "ref_length": "Int64", "polyA_motif_found": "string",
                "ratio_TSS": "Float64", "jxnHash": "string"}
JUNCTION_DTYPES = {"isoform": "string", "chrom": "string", "strand": "string",
                   "junction_number": "string", "genomic_start_coord": "Int64",
                   "genomic_end_coord": "Int64", "junction_category": "string",
                   "diff_to_Ref_start_site": "Int64",
                   "diff_to_Ref_end_site": "Int64", "canonical": "string",
                   "total_coverage_unique": "Int64"}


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


def _read_text(path: str) -> pd.DataFrame:
    """Read a text table as SQANTI3-QC tables are read back.

    Args:
        path: tab-separated table.

    Returns:
        The table.
    """
    result = pd.read_csv(path, sep="\t")

    return result


def _reads(chroms: list[str]) -> list[dict]:
    """Reads of a sample: multi-exon, monoexon, novel and with missing values.

    Args:
        chroms: Three chromosome names to place the reads on.

    Returns:
        One dict per read with its classification fields and exons.
    """
    first, second, third = chroms
    result = [
        {"isoform": "r1", "chrom": first, "strand": "+",
         "category": "full-splice_match", "gene": "G1", "transcript": "T1",
         "exons": [(100, 200), (300, 400), (500, 600)], "rts": "FALSE",
         "polya": "TRUE", "ratio": 1.5},
        {"isoform": "r2", "chrom": first, "strand": "+",
         "category": "intergenic", "gene": "novelGene_1",
         "transcript": "novel", "exons": [(1000, 1500)], "rts": "NA",
         "polya": "FALSE", "ratio": None},
        {"isoform": "r3", "chrom": second, "strand": "-",
         "category": "novel_in_catalog", "gene": "G2", "transcript": "NA",
         "exons": [(10, 20), (40, 50)], "rts": "TRUE", "polya": "FALSE",
         "ratio": 0.25},
        {"isoform": "r4", "chrom": third, "strand": "+",
         "category": "genic_intron", "gene": "novelGene_2",
         "transcript": "novel", "exons": [(70, 90), (120, 150)],
         "rts": "FALSE", "polya": "TRUE", "ratio": 3.0},
        # Back on the first chromosome: a second run of its rows
        {"isoform": "r5", "chrom": first, "strand": "-",
         "category": "intergenic", "gene": "novelGene_3",
         "transcript": "novel", "exons": [(1400, 1450), (1480, 1490)],
         "rts": "FALSE", "polya": "NA", "ratio": 2.0},
    ]

    return result


def _write_text_sample(sample_dir: str, sample: str,
                       reads: list[dict]) -> None:
    """Write the text classification and junctions of a sample as
    SQANTI3-QC does.

    Args:
        sample_dir: Folder of the sample.
        sample: Sample name, prefix of its files.
        reads: Reads made by _reads.
    """
    os.makedirs(sample_dir, exist_ok=True)
    class_rows = []
    junction_rows = []
    for read in reads:
        start = read["exons"][0][0] - 1
        end = read["exons"][-1][1]
        ref_length = 700 if read["transcript"] == "T1" else "NA"
        class_rows.append([read["isoform"], read["chrom"], start, end,
                           read["strand"], end - start, len(read["exons"]),
                           read["category"], "x", "x", read["gene"],
                           read["transcript"], ref_length, read["rts"],
                           read["polya"],
                           "NA" if read["ratio"] is None else read["ratio"]])
        exon_pairs = zip(read["exons"], read["exons"][1:])
        for number, (left, right) in enumerate(exon_pairs):
            offset = "NA" if read["category"] == "intergenic" else number
            junction_rows.append([read["isoform"], read["chrom"],
                                  read["strand"], f"junction_{number + 1}",
                                  left[1] + 1, right[0] - 1, "known",
                                  offset, offset, "canonical",
                                  "NA" if number else 7])
    pd.DataFrame(class_rows, columns=CLASS_COLUMNS).to_csv(
        os.path.join(sample_dir, f"{sample}_classification.txt"),
        sep="\t", index=False)
    pd.DataFrame(junction_rows, columns=JUNCTION_COLUMNS).to_csv(
        os.path.join(sample_dir, f"{sample}_junctions.txt"),
        sep="\t", index=False)


def _to_parquet(sample_dir: str, sample: str) -> None:
    """Convert the QC tables of a sample to Parquet, as the QC does with
    --parquet, removing the text.

    Args:
        sample_dir: Folder of the sample.
        sample: Sample name, prefix of its files.
    """
    for table in ("classification", "junctions"):
        txt = os.path.join(sample_dir, f"{sample}_{table}.txt")
        write_table_parquet(txt, os.path.splitext(txt)[0] + ".parquet")
        os.remove(txt)


# Chromosome names with and without 'chr', with '_', and only numbers (an
# integer column in Parquet)
CHROM_SETS = [["chr1", "chr2", "chrUn_KI270742v1"], ["1", "2", "X"],
              ["1", "2", "3"]]


class TestExistingTable:
    """The text table is used when present, else its Parquet table."""

    def test_choice(self, tmp_path):
        txt = str(tmp_path / "S1_junctions.txt")
        parquet = str(tmp_path / "S1_junctions.parquet")
        assert existing_table(txt) == txt
        open(parquet, "w").close()
        assert existing_table(txt) == parquet
        open(txt, "w").close()
        assert existing_table(txt) == txt

    def test_missing_qc_outputs(self, tmp_path):
        sample_dir = str(tmp_path / "S1")
        _write_text_sample(sample_dir, "S1", _reads(CHROM_SETS[0]))
        args = SimpleNamespace(sqanti_dirs=str(tmp_path), SKIPHASH=False)
        assert _missing_qc_outputs(args, "S1", "S1") == []
        _to_parquet(sample_dir, "S1")
        assert _missing_qc_outputs(args, "S1", "S1") == []
        os.remove(os.path.join(sample_dir, "S1_junctions.parquet"))
        assert _missing_qc_outputs(args, "S1", "S1") == ["S1_junctions.txt"]


class TestUjcChains:
    """Chains from Parquet are those of the awk program."""

    @pytest.mark.parametrize("chroms", CHROM_SETS)
    # Batches of 1 and 2 rows split reads between batches
    @pytest.mark.parametrize("batch_rows", [1, 2, 3, 1 << 20])
    def test_same_as_awk(self, tmp_path, chroms, batch_rows):
        sample_dir = str(tmp_path / "S1")
        _write_text_sample(sample_dir, "S1", _reads(chroms))
        prefix = os.path.join(sample_dir, "S1")
        _build_ujc_chains(prefix, prefix)
        expected = pd.read_csv(f"{prefix}tmp_UJC.txt", sep="\t",
                               names=["isoform", "jxn_string"], dtype=str)
        write_table_parquet(f"{prefix}_junctions.txt",
                            f"{prefix}_junctions.parquet")
        _write_parquet_ujc_chains(f"{prefix}_junctions.parquet",
                                  f"{prefix}_chains.parquet", batch_rows)
        pd.testing.assert_frame_equal(
            pd.read_parquet(f"{prefix}_chains.parquet"), expected)

    def test_build_replaces_other_format(self, tmp_path):
        sample_dir = str(tmp_path / "S1")
        _write_text_sample(sample_dir, "S1", _reads(CHROM_SETS[0]))
        prefix = os.path.join(sample_dir, "S1")
        _build_ujc_chains(prefix, prefix)
        _to_parquet(sample_dir, "S1")
        _build_ujc_chains(prefix, prefix)
        assert not os.path.exists(f"{prefix}tmp_UJC.txt")
        assert existing_table(f"{prefix}tmp_UJC.txt").endswith(".parquet")


class TestReadUjcChains:
    """The UJC step reads a classification in Parquet as its text."""

    @pytest.mark.parametrize("chroms", CHROM_SETS)
    def test_same_as_text(self, tmp_path, chroms):
        text_dir = str(tmp_path / "text" / "S1")
        parquet_dir = str(tmp_path / "parquet" / "S1")
        for sample_dir in (text_dir, parquet_dir):
            _write_text_sample(sample_dir, "S1", _reads(chroms))
        _to_parquet(parquet_dir, "S1")
        text_prefix = os.path.join(text_dir, "S1")
        parquet_prefix = os.path.join(parquet_dir, "S1")
        _build_ujc_chains(text_prefix, text_prefix)
        _build_ujc_chains(parquet_prefix, parquet_prefix)
        pd.testing.assert_frame_equal(
            _read_ujc_chains(parquet_prefix, parquet_prefix),
            _read_ujc_chains(text_prefix, text_prefix))


class TestReadsClassification:
    """The reads classification of Parquet QC tables is the text one."""

    @pytest.mark.parametrize("chroms", CHROM_SETS)
    @pytest.mark.parametrize("parquet_option", [False, True])
    def test_same_as_text(self, tmp_path, chroms, parquet_option):
        text_out = str(tmp_path / "text")
        parquet_out = str(tmp_path / "parquet")
        for out_dir in (text_out, parquet_out):
            _write_text_sample(os.path.join(out_dir, "S1"), "S1",
                               _reads(chroms))
        # Parquet QC tables, or text ones with --parquet
        if not parquet_option:
            _to_parquet(os.path.join(parquet_out, "S1"), "S1")
        design = pd.DataFrame({"sampleID": ["S1"], "file_acc": ["S1"]})
        for out_dir, parquet in ((text_out, False),
                                 (parquet_out, parquet_option)):
            args = SimpleNamespace(OUTPUT=out_dir, sqanti_dirs=None, jobs=1,
                                   cpus=1, keep_intermediates=False,
                                   parquet=parquet)
            make_UJC_hash(args, design)

        expected = _read_text(os.path.join(text_out, "S1",
                                           "S1_reads_classification.txt"))
        result = _read_parquet(os.path.join(parquet_out, "S1",
                                            "S1_reads_classification.parquet"))
        pd.testing.assert_frame_equal(result, expected)
        assert "novelGene_" in result.loc[1, "associated_gene"]
        # Only the reads classification and the junctions are left
        remaining = sorted(os.listdir(os.path.join(parquet_out, "S1")))
        junctions = ("S1_junctions.txt" if parquet_option
                     else "S1_junctions.parquet")
        assert remaining == sorted([junctions,
                                    "S1_reads_classification.parquet"])


class TestTablesStage:
    """The tables stage loads Parquet tables as their text."""

    @pytest.mark.parametrize("chroms", CHROM_SETS)
    def test_load_classification(self, tmp_path, chroms):
        sample_dir = str(tmp_path / "S1")
        _write_text_sample(sample_dir, "S1", _reads(chroms))
        txt = os.path.join(sample_dir, "S1_classification.txt")
        parquet = os.path.join(sample_dir, "S1_classification.parquet")
        write_table_parquet(txt, parquet)
        # jxnHash is absent: the tolerant load skips it in both formats
        columns = list(CLASS_DTYPES)
        pd.testing.assert_frame_equal(
            load_sqanti_file(parquet, columns, CLASS_DTYPES, tolerant=True),
            load_sqanti_file(txt, columns, CLASS_DTYPES, tolerant=True))

    @pytest.mark.parametrize("chroms", CHROM_SETS)
    def test_junction_blocks(self, tmp_path, chroms):
        sample_dir = str(tmp_path / "S1")
        _write_text_sample(sample_dir, "S1", _reads(chroms))
        txt = os.path.join(sample_dir, "S1_junctions.txt")
        parquet = os.path.join(sample_dir, "S1_junctions.parquet")
        write_table_parquet(txt, parquet)
        columns = list(JUNCTION_DTYPES)
        text_blocks = list(_junction_blocks(txt, columns, JUNCTION_DTYPES))
        parquet_blocks = list(_junction_blocks(parquet, columns,
                                               JUNCTION_DTYPES))
        assert len(parquet_blocks) == len(text_blocks) == 3
        for result, expected in zip(parquet_blocks, text_blocks):
            pd.testing.assert_frame_equal(result, expected)

    def test_junction_blocks_mixed_row_groups(self, tmp_path, monkeypatch):
        # Row groups of several chromosomes (a table not written by the QC)
        # are read whole and split, with the same blocks
        sample_dir = str(tmp_path / "S1")
        _write_text_sample(sample_dir, "S1", _reads(CHROM_SETS[0]))
        txt = os.path.join(sample_dir, "S1_junctions.txt")
        parquet = os.path.join(sample_dir, "S1_junctions.parquet")
        pd.read_csv(txt, sep="\t").to_parquet(parquet, index=False)
        columns = list(JUNCTION_DTYPES)
        for result, expected in zip(
                _junction_blocks(parquet, columns, JUNCTION_DTYPES),
                _junction_blocks(txt, columns, JUNCTION_DTYPES)):
            pd.testing.assert_frame_equal(result, expected)

    def test_empty_junctions(self, tmp_path):
        txt = str(tmp_path / "S1_junctions.txt")
        parquet = str(tmp_path / "S1_junctions.parquet")
        pd.DataFrame(columns=JUNCTION_COLUMNS).to_csv(txt, sep="\t",
                                                      index=False)
        write_table_parquet(txt, parquet)
        columns = list(JUNCTION_DTYPES)
        pd.testing.assert_frame_equal(
            next(_junction_blocks(parquet, columns, JUNCTION_DTYPES)),
            next(_junction_blocks(txt, columns, JUNCTION_DTYPES)))


class TestSummaryTables:
    """Summary tables in Parquet read as their CSV."""

    def test_same_as_csv(self, tmp_path):
        table = pd.DataFrame({
            "sampleID": pd.array(["S1", "S2", "S3"], dtype="string[pyarrow]"),
            "condition": ["a", "b", np.nan],
            "category": pd.Categorical(["FSM", "ISM", "FSM"]),
            "count": pd.array([3, pd.NA, 1], dtype="Int64"),
            "n": [1, 2, 3],
            "perc": [0.5, np.nan, 12.25],
        })
        csv = str(tmp_path / "t.csv")
        parquet = str(tmp_path / "t.parquet")
        table.to_csv(csv, index=False)
        _write_summary_parquet(table, parquet)
        pd.testing.assert_frame_equal(_read_parquet(parquet),
                                      pd.read_csv(csv))

    def test_export_writes_listed_tables(self, tmp_path):
        args = SimpleNamespace(inFACTOR=None, OUT=str(tmp_path), PREFIX="p",
                               ALLTABLES=False, parquet=True)
        table = pd.DataFrame({"sampleID": ["S1"], "temp_factor": [0],
                              "n": [1]})
        sqanti_reads_plots._export_reads_tables(
            args, "temp_factor",
            [(table, "_gene_counts.csv"), (table, "_length_summary.csv")],
            [])
        assert sorted(os.listdir(tmp_path)) == ["p_gene_counts.parquet",
                                                "p_length_summary.csv"]
        assert list(pd.read_parquet(tmp_path / "p_gene_counts.parquet")
                    .columns) == ["sampleID", "n"]
