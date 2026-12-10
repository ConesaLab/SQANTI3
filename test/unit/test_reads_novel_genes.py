"""
test_reads_novel_genes.py

Unit tests for the novel genes of SQANTI-reads: the intergenic and
genic_intron reads of all the samples are grouped into novel genes by exon
overlap (novel_gene_loci), and make_UJC_hash writes the gene name and one
monoexon UJC per novel gene to the reads classification of every sample.
It also checks that the QC files of each sample are removed once they are
no longer read, unless --keep_intermediates is given, and that the
junction chains are joined to the classification as the merge did, also
when the tables are read in several blocks.

Version: 1.4
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-10
"""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

import pytest

import sqanti3_reads
from sqanti3_reads import (_read_ujc_chains, make_UJC_hash, novel_gene_loci,
                           remove_qc_intermediates)

# Columns of the classification up to associated_transcript, as SQANTI3-QC
# writes them
CLASS_COLUMNS = ["isoform", "chrom", "start", "end", "strand", "length",
                 "exons", "structural_category", "subcategory", "FSM_class",
                 "associated_gene", "associated_transcript"]
# Columns of the junction table up to the intron coordinates, as SQANTI3-QC
# writes them
JUNCTION_COLUMNS = ["isoform", "chrom", "strand", "junction_number",
                    "genomic_start_coord", "genomic_end_coord"]


def _novel_reads(rows: list[tuple]) -> pd.DataFrame:
    """Build the novel-read table that novel_gene_loci takes.

    Args:
        rows: (chr, strand, 0-based start, end, jxn_string or None) tuples.

    Returns:
        DataFrame with the columns novel_gene_loci reads, as strings.
    """
    result = pd.DataFrame(rows, columns=["chr", "strand", "start", "end",
                                         "jxn_string"])
    result[["start", "end"]] = result[["start", "end"]].astype(str)
    result["jxn_string"] = result["jxn_string"].fillna(np.nan)

    return result


class TestNovelGeneLoci:
    """Reads join a novel gene only through overlapping exons."""

    def test_groups(self):
        reads = _novel_reads([
            ("chr1", "+", 999, 1500, None),                 # a: 1000-1500
            ("chr1", "+", 1399, 2000, None),                # b: overlaps a
            ("chr1", "+", 1899, 5100, "chr1_+_2101_4999"),  # c: overlaps b
            ("chr1", "+", 2999, 3500, None),                # d: in c's intron
            ("chr1", "+", 3500, 3600, None),                # e: next to d
            ("chr1", "-", 999, 1500, None),                 # f: other strand
            ("chrUn_KI270742v1", "+", 99, 400,
             "chrUn_KI270742v1_+_200_299"),                 # g: '_' in chrom
        ])
        expected = [
            "novelGene_chr1_+_1000_5100", "novelGene_chr1_+_1000_5100",
            "novelGene_chr1_+_1000_5100", "novelGene_chr1_+_3000_3500",
            "novelGene_chr1_+_3501_3600", "novelGene_chr1_-_1000_1500",
            "novelGene_chrUn_KI270742v1_+_100_400",
        ]
        assert novel_gene_loci(reads).tolist() == expected

    def test_chain_through_later_read(self):
        # Two exons of one read join reads that do not overlap each other
        reads = _novel_reads([
            ("chr2", "+", 99, 200, None),
            ("chr2", "+", 899, 1000, None),
            ("chr2", "+", 149, 950, "chr2_+_301_799"),
        ])
        assert novel_gene_loci(reads).nunique() == 1

    def test_empty(self):
        result = novel_gene_loci(_novel_reads([]))
        assert result.empty


def _write_sample(out_dir: str, sample: str, reads: list[dict]) -> None:
    """Write the classification and junction table of one sample.

    Args:
        out_dir: SQANTI-reads output directory.
        sample: Sample name, also used as file_acc.
        reads: One dict per read with isoform, chrom, strand, category, gene,
            transcript and exons (1-based (start, end) tuples).
    """
    sample_dir = os.path.join(out_dir, sample)
    os.makedirs(sample_dir, exist_ok=True)
    class_rows = []
    junction_rows = []
    for read in reads:
        start = read["exons"][0][0] - 1
        end = read["exons"][-1][1]
        class_rows.append([read["isoform"], read["chrom"], start, end,
                           read["strand"], end - start, len(read["exons"]),
                           read["category"], "x", "x", read["gene"],
                           read["transcript"]])
        # One row per intron, between consecutive exons, as SQANTI3-QC writes it
        for number, (left, right) in enumerate(zip(read["exons"], read["exons"][1:])):
            junction_rows.append([read["isoform"], read["chrom"], read["strand"],
                                  f"junction_{number + 1}", left[1] + 1,
                                  right[0] - 1])
    pd.DataFrame(class_rows, columns=CLASS_COLUMNS).to_csv(
        os.path.join(sample_dir, f"{sample}_classification.txt"),
        sep="\t", index=False)
    pd.DataFrame(junction_rows, columns=JUNCTION_COLUMNS).to_csv(
        os.path.join(sample_dir, f"{sample}_junctions.txt"),
        sep="\t", index=False, lineterminator="\r\n")


def _novel(isoform: str, number: int, exons: list[tuple]) -> dict:
    """Intergenic read named as SQANTI3-QC names it (one name per read)."""
    result = {"isoform": isoform, "chrom": "chr1", "strand": "+",
              "category": "intergenic", "gene": f"novelGene_{number}",
              "transcript": "novel", "exons": exons}

    return result


class TestMakeUjcHash:
    """Novel genes get the same name and monoexon UJC in every sample."""

    def test_two_samples(self, tmp_path):
        out_dir = str(tmp_path)
        fsm = {"isoform": "fsm", "chrom": "chr1", "strand": "+",
               "category": "full-splice_match", "gene": "GENE1",
               "transcript": "TX1", "exons": [(100, 200), (300, 400)]}
        _write_sample(out_dir, "S1", [
            fsm,
            _novel("m1", 1, [(1000, 1500)]),
            _novel("m2", 2, [(1450, 1700)]),
            _novel("x1", 3, [(1650, 1800), (2500, 2600)]),
            {"isoform": "as1", "chrom": "chr1", "strand": "-",
             "category": "antisense", "gene": "novelGene_GENE1_AS",
             "transcript": "novel", "exons": [(1000, 1500)]},
        ])
        _write_sample(out_dir, "S2", [_novel("m3", 1, [(1100, 1300)])])
        design = pd.DataFrame({"sampleID": ["S1", "S2"],
                               "file_acc": ["S1", "S2"]})
        args = SimpleNamespace(OUTPUT=out_dir, sqanti_dirs=None, jobs=2,
                               cpus=2, keep_intermediates=False)
        make_UJC_hash(args, design)

        s1 = pd.read_csv(os.path.join(out_dir, "S1", "S1_reads_classification.txt"),
                         sep="\t").set_index("isoform")
        s2 = pd.read_csv(os.path.join(out_dir, "S2", "S2_reads_classification.txt"),
                         sep="\t").set_index("isoform")
        gene = "novelGene_chr1_+_1000_2600"
        assert s1.loc[["m1", "m2", "x1"], "associated_gene"].tolist() == [gene] * 3
        assert s2.loc["m3", "associated_gene"] == gene
        # One monoexon UJC per novel gene, in both samples
        assert s1.loc["m1", "jxnHash"] == s1.loc["m2", "jxnHash"] == s2.loc["m3", "jxnHash"]
        assert s1.loc["m1", "jxn_string"] == f"chr1_+_monoexon_{gene}_intergenic"
        # Multi-exon and annotated reads keep their chains and genes
        assert s1.loc["x1", "jxn_string"] == "chr1_+_1801_2499"
        assert s1.loc["fsm", "associated_gene"] == "GENE1"
        assert s1.loc["fsm", "jxn_string"] == "chr1_+_201_299"
        # Antisense reads already have a stable name and keep their span key
        assert s1.loc["as1", "associated_gene"] == "novelGene_GENE1_AS"
        assert s1.loc["as1", "jxn_string"] == "chr1_-_999_1500_monoexon_antisense"
        assert not any(name.endswith("tmp_UJC.txt")
                       for name in os.listdir(os.path.join(out_dir, "S1")))
        # Without --keep_intermediates the QC classification is removed once
        # the reads classification is written; the junctions stay for the
        # tables
        assert sorted(os.listdir(os.path.join(out_dir, "S2"))) == [
            "S2_junctions.txt", "S2_reads_classification.txt"]

    def test_keep_intermediates(self, tmp_path):
        out_dir = str(tmp_path)
        _write_sample(out_dir, "S1", [_novel("m1", 1, [(1000, 1500)])])
        design = pd.DataFrame({"sampleID": ["S1"], "file_acc": ["S1"]})
        args = SimpleNamespace(OUTPUT=out_dir, sqanti_dirs=None, jobs=1,
                               cpus=1, keep_intermediates=True)
        make_UJC_hash(args, design)

        assert sorted(os.listdir(os.path.join(out_dir, "S1"))) == [
            "S1_classification.txt", "S1_junctions.txt",
            "S1_reads_classification.txt"]


class TestRemoveQcIntermediates:
    """Only the listed entries of a sample's QC folder are kept."""

    def test_keeps_listed_entries(self, tmp_path):
        for name in ["S1_classification.txt", "S1_junctions.txt",
                     "S1_corrected.gtf", "S1_corrected.sam",
                     "S1_corrected.fasta", "S1_corrected.genePred"]:
            (tmp_path / name).write_text("x")
        for folder in ["logs", "TD2"]:
            (tmp_path / folder).mkdir()
            (tmp_path / folder / "file.txt").write_text("x")
        keep = {"S1_classification.txt", "S1_junctions.txt",
                "S1_corrected.gtf", "logs"}
        remove_qc_intermediates(str(tmp_path), keep)

        assert sorted(os.listdir(tmp_path)) == sorted(keep)
        assert os.listdir(tmp_path / "logs") == ["file.txt"]


def _reference_ujc_chains(prefix: str) -> pd.DataFrame:
    """Join the classification and the chains as _read_ujc_chains did
    before (C parser and left merge).

    Args:
        prefix: Prefix of the classification and of the tmp_UJC file.

    Returns:
        The joined table.
    """
    clas_df = pd.read_csv(f"{prefix}_classification.txt", sep="\t",
                          usecols=[0, 1, 2, 3, 4, 7, 11], dtype="str")
    clas_df.columns = ["isoform", "chr", "start", "end", "strand",
                       "structural_category", "associated_transcript"]
    ujc_df = pd.read_csv(f"{prefix}tmp_UJC.txt", sep="\t",
                         names=["isoform", "jxn_string"], dtype="str")
    result = pd.merge(clas_df, ujc_df, on="isoform", how="left")

    return result


class TestReadUjcChains:
    """The chains are joined as the left merge joined them."""

    @pytest.mark.parametrize("chains", [
        "r1\tchr1_+_200_300\nr3\tchr2_-_10_20_40_50\n",
        "",
        "r1\tchr1_+_200_300\nr1\tchr1_+_200_301\nr3\tchr2_-_10_20\n"])
    # 256 bytes read the classification in several blocks, with missing
    # values in some of them only
    @pytest.mark.parametrize("block_size", [1 << 20, 256])
    def test_same_as_merge(self, tmp_path, monkeypatch, chains, block_size):
        monkeypatch.setattr(sqanti3_reads, "TEXT_READ_BLOCK_SIZE", block_size)
        prefix = str(tmp_path / "S1")
        rows = [["r1", "chr1", 100, 400, "+", 300, 2, "full-splice_match",
                 "x", "x", "G1", "T1"],
                ["r2", "chr1", 500, 600, "+", 100, 1, "intergenic", "x", "x",
                 "novelGene_1", "novel"],
                ["r3", "chr2", 5, 60, "-", 55, 3, "novel_in_catalog", "x",
                 "x", "G2", "NA"],
                ["r4", "chrUn_KI270742v1", 7, 90, "+", 83, 1, "genic",
                 "x", "x", "G3", ""]]
        # Other values that pandas reads as missing, and a quoted one
        rows += [[f"r{5 + i}", "chr3", 1, 9, "+", 8, 1, "genic", "x", "x",
                  "G4", value]
                 for i, value in enumerate(["nan", "None", "N/A", "null",
                                            "<NA>", '"T9"', "NA1"])]
        pd.DataFrame(rows, columns=CLASS_COLUMNS).to_csv(
            f"{prefix}_classification.txt", sep="\t", index=False,
            quoting=3)
        with open(f"{prefix}tmp_UJC.txt", "w") as out:
            out.write(chains)

        pd.testing.assert_frame_equal(_read_ujc_chains(prefix, prefix),
                                      _reference_ujc_chains(prefix))
