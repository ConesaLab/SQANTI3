"""
test_sample_summaries.py

Per-sample summaries of the tables stage of SQANTI-reads, and the reading
of the junction table one chromosome at a time, give the same tables as
the implementations they replaced.

Version: 1.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-10
"""

import io
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__),
                                                "..", "..", "..")))

from src.utilities.sqanti_reads_plots import (  # noqa: E402
    TEXT_DTYPE,
    _chromosome_row_runs,
    _junction_blocks,
    _sqanti_read_dtypes,
    _summarize_jxn_offsets,
    _summarize_site_offsets,
    _summarize_subcategory,
    merge_dfs,
    merge_ref_genes,
)

# Columns and types of the junction table read by the tables stage.
JXN_DTYPES = {'isoform': 'string', 'chrom': 'string', 'strand': 'string',
              'junction_number': 'string', 'genomic_start_coord': 'Int64',
              'genomic_end_coord': 'Int64', 'junction_category': 'string',
              'diff_to_Ref_start_site': 'Int64',
              'diff_to_Ref_end_site': 'Int64', 'canonical': 'string',
              'total_coverage_unique': 'Int64'}
# Missing-value spellings written to the random junction table.
NA_SPELLINGS = ['NA', '', 'nan', 'NaN', 'None', 'null', '<NA>', 'N/A']


def _old_summarize_subcategory(class_DF: pd.DataFrame, categories: list[str],
                               wanted: list[str], sample_id: str,
                               exp_factor: str,
                               exp_factor_val: str) -> pd.DataFrame:
    """Implementation of _summarize_subcategory before the column subset.

    Args:
        class_DF: Classification table of a sample.
        categories: Structural categories present in the sample.
        wanted: Structural categories to summarise.
        sample_id: Sample identifier.
        exp_factor: Name of the experimental factor column.
        exp_factor_val: Value of the experimental factor.

    Returns:
        Per-subcategory read counts, empty when no wanted category occurs.
    """
    result = pd.DataFrame()
    if any(w in categories for w in wanted):
        result = class_DF[class_DF['structural_category'].isin(wanted)].copy()
        result['sampleID'] = sample_id
        result = result.pivot_table(index='sampleID', columns='subcategory',
                                    aggfunc='count',
                                    fill_value=0)['isoform'].reset_index()
        result[exp_factor] = exp_factor_val

    return result


def _class_table(n_rows: int, seed: int) -> pd.DataFrame:
    """Random classification table with missing values in every column.

    Args:
        n_rows: Number of reads.
        seed: Seed of the random generator.

    Returns:
        Table with the columns the subcategory summary sees in a sample.
    """
    rng = np.random.default_rng(seed)
    categories = np.array(['full-splice_match', 'incomplete-splice_match',
                           'novel_in_catalog', 'novel_not_in_catalog'])
    subcategories = np.array(['reference_match', 'alternative_3end',
                              'mono-exon', 'combination_of_known_junctions',
                              None])
    lengths = pd.array(rng.integers(100, 5000, n_rows), dtype='Int64')
    lengths[rng.random(n_rows) < 0.2] = pd.NA
    result = pd.DataFrame({
        'isoform': pd.array([f'read{i}' for i in range(n_rows)],
                            dtype=TEXT_DTYPE),
        'associated_gene': pd.array(
            np.where(rng.random(n_rows) < 0.3, None,
                     rng.choice(['g1', 'g2', 'g3'], n_rows)),
            dtype=TEXT_DTYPE),
        'structural_category': pd.array(rng.choice(categories, n_rows),
                                        dtype=TEXT_DTYPE),
        'subcategory': pd.array(rng.choice(subcategories, n_rows),
                                dtype=TEXT_DTYPE),
        'length': lengths,
        'perc_A_downstream_TTS': np.where(rng.random(n_rows) < 0.5, np.nan,
                                          rng.random(n_rows)),
    })

    return result


def test_summarize_subcategory_matches_all_columns() -> None:
    """Same counts as counting every column, for every category."""
    class_DF = _class_table(500, 7)
    categories = list(class_DF['structural_category'].unique())
    for wanted in (['full-splice_match'], ['incomplete-splice_match'],
                   ['novel_in_catalog'], ['novel_not_in_catalog'],
                   ['antisense']):
        expected = _old_summarize_subcategory(class_DF, categories, wanted,
                                              'S1', 'factor', 'A')
        observed = _summarize_subcategory(class_DF, categories, wanted, 'S1',
                                          'factor', 'A')
        pd.testing.assert_frame_equal(observed, expected)


def test_summarize_subcategory_without_subcategories() -> None:
    """Empty summary, not KeyError, when no read has a subcategory."""
    class_DF = _class_table(50, 3)
    class_DF['subcategory'] = pd.array([None] * len(class_DF),
                                       dtype=TEXT_DTYPE)
    categories = list(class_DF['structural_category'].unique())
    with pytest.raises(KeyError):
        _old_summarize_subcategory(class_DF, categories,
                                   ['full-splice_match'], 'S1', 'factor', 'A')
    observed = _summarize_subcategory(class_DF, categories,
                                      ['full-splice_match'], 'S1', 'factor',
                                      'A')
    assert observed.empty


def test_summarize_subcategory_partial_subcategories() -> None:
    """Reads without a subcategory are left out, as before."""
    class_DF = _class_table(200, 11)
    is_fsm = class_DF['structural_category'] == 'full-splice_match'
    class_DF.loc[is_fsm & (class_DF.index % 2 == 0), 'subcategory'] = None
    categories = list(class_DF['structural_category'].unique())
    expected = _old_summarize_subcategory(class_DF, categories,
                                          ['full-splice_match'], 'S1',
                                          'factor', 'A')
    observed = _summarize_subcategory(class_DF, categories,
                                      ['full-splice_match'], 'S1', 'factor',
                                      'A')
    pd.testing.assert_frame_equal(observed, expected)


def _old_junction_blocks(jxn_file: str, col_Lst: list[str],
                         dtype_Dct: dict[str, str]):
    """Implementation of _junction_blocks before pyarrow parsed the rows.

    Args:
        jxn_file: Junction table.
        col_Lst: Columns to read.
        dtype_Dct: Type of each column.

    Yields:
        The rows of each chromosome, with their index in the whole table.
    """
    runs = _chromosome_row_runs(jxn_file)
    read_dtypes, int_cols = _sqanti_read_dtypes(dtype_Dct)
    with open(jxn_file, 'rb') as handle:
        header = handle.readline()
        for chrom_runs in runs.values():
            parts = [header]
            for start, end, _, _ in chrom_runs:
                handle.seek(start)
                parts.append(handle.read(end - start))
            block = pd.read_csv(io.BytesIO(b''.join(parts)), sep="\t",
                                usecols=col_Lst, dtype=read_dtypes,
                                low_memory=True)
            for col in int_cols:
                block[col] = block[col].astype('Int64')
            block.index = np.concatenate(
                [np.arange(first, first + n_rows)
                 for _, _, first, n_rows in chrom_runs])
            yield block


def _old_summarize_jxn_offsets(jxn_DF: pd.DataFrame, sample_id: str,
                               exp_factor: str, exp_factor_val: str,
                               window: int = 15) -> pd.DataFrame:
    """Implementation of _summarize_jxn_offsets before the early filter.

    Args:
        jxn_DF: Junction rows.
        sample_id: Sample identifier.
        exp_factor: Name of the experimental factor column.
        exp_factor_val: Value of the experimental factor.
        window: Largest offset kept, in bp.

    Returns:
        Counts per site, offset and canonical flag.
    """
    cols = ["sampleID", exp_factor, "site", "offset", "canonical", "count"]
    result = pd.DataFrame(columns=cols)
    df = jxn_DF[["strand", "diff_to_Ref_start_site", "diff_to_Ref_end_site",
                 "canonical"]].copy()
    for c in ("diff_to_Ref_start_site", "diff_to_Ref_end_site"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    can = df["canonical"]
    plus, minus = df["strand"] == "+", df["strand"] == "-"
    parts = [
        pd.DataFrame({"site": "donor", "canonical": can,
                      "offset": df["diff_to_Ref_start_site"].where(plus)}),
        pd.DataFrame({"site": "acceptor", "canonical": can,
                      "offset": df["diff_to_Ref_end_site"].where(plus)}),
        pd.DataFrame({"site": "acceptor", "canonical": can,
                      "offset": df["diff_to_Ref_start_site"].where(minus)}),
        pd.DataFrame({"site": "donor", "canonical": can,
                      "offset": df["diff_to_Ref_end_site"].where(minus)}),
    ]
    long = pd.concat(parts, ignore_index=True).dropna(subset=["offset"])
    long = long[long["offset"].abs() <= window]
    if not long.empty:
        long["offset"] = long["offset"].astype(int)
        long["canonical"] = long["canonical"].fillna("NA").astype(str)
        result = (long.groupby(["site", "offset", "canonical"], observed=True)
                  .size().reset_index(name="count"))
        result["sampleID"] = sample_id
        result[exp_factor] = exp_factor_val
        result = result[cols]

    return result


def _old_summarize_site_offsets(jxn_DF: pd.DataFrame, sample_id: str,
                                exp_factor: str, exp_factor_val: str,
                                window: int = 15) -> pd.DataFrame:
    """Implementation of _summarize_site_offsets before the early filter.

    Args:
        jxn_DF: Junction rows.
        sample_id: Sample identifier.
        exp_factor: Name of the experimental factor column.
        exp_factor_val: Value of the experimental factor.
        window: Largest offset kept, in bp.

    Returns:
        Median offset and number of observations per reference site.
    """
    cols = ["sampleID", exp_factor, "ref_key", "site_type", "median_offset",
            "n"]
    result = pd.DataFrame(columns=cols)
    need = ["chrom", "strand", "genomic_start_coord", "genomic_end_coord",
            "diff_to_Ref_start_site", "diff_to_Ref_end_site"]
    df = jxn_DF[need].copy()
    plus, minus = df["strand"] == "+", df["strand"] == "-"

    def _part(site_type, mask, coord_col, diff_col):
        d = df[mask]
        return pd.DataFrame({"chrom": d["chrom"], "strand": d["strand"],
                             "ref_coord": d[coord_col] + d[diff_col],
                             "offset": d[diff_col], "site_type": site_type})

    parts = [
        _part("donor", plus, "genomic_start_coord", "diff_to_Ref_start_site"),
        _part("acceptor", plus, "genomic_end_coord", "diff_to_Ref_end_site"),
        _part("acceptor", minus, "genomic_start_coord",
              "diff_to_Ref_start_site"),
        _part("donor", minus, "genomic_end_coord", "diff_to_Ref_end_site"),
    ]
    long = pd.concat(parts, ignore_index=True).dropna(
        subset=["ref_coord", "offset"])
    long = long[long["offset"].abs() <= window]
    if not long.empty:
        result = (long.groupby(["chrom", "strand", "ref_coord", "site_type"],
                               observed=True, dropna=False)["offset"]
                  .agg(median_offset="median", n="size").reset_index())
        result["ref_key"] = (result["chrom"].astype(str) + ":"
                             + result["strand"].astype(str) + ":"
                             + result["ref_coord"].astype("int64").astype(str))
        result = result.sort_values(["ref_key", "site_type"],
                                    ignore_index=True)
        result["sampleID"] = sample_id
        result[exp_factor] = exp_factor_val
        result = result[cols]

    return result


def _write_junction_table(path: str, n_rows: int, seed: int) -> None:
    """Write a random junction table, chromosomes split in several runs.

    Args:
        path: File to write.
        n_rows: Number of junction rows.
        seed: Seed of the random generator.
    """
    rng = np.random.default_rng(seed)
    columns = ['isoform', 'chrom', 'strand', 'junction_number',
               'genomic_start_coord', 'genomic_end_coord',
               'junction_category', 'transcript_coord',
               'diff_to_Ref_start_site', 'diff_to_Ref_end_site',
               'canonical', 'total_coverage_unique']

    def _maybe_na(values: list[str], rate: float) -> list[str]:
        missing = rng.random(len(values)) < rate
        return [str(rng.choice(NA_SPELLINGS)) if m else v
                for v, m in zip(values, missing)]

    # Runs of a few rows each, so that chromosomes come back several times
    chroms = np.repeat(rng.choice(['chr1', 'chr2', 'chrX', 'chrUn_KI1'],
                                  n_rows // 5 + 1), 5)[:n_rows]
    starts = rng.integers(1, 10_000_000, n_rows)
    columns_data = {
        'isoform': [f'read{i // 3}' for i in range(n_rows)],
        'chrom': list(chroms),
        'strand': _maybe_na(list(rng.choice(['+', '-'], n_rows)), 0.05),
        'junction_number': [f'junction_{i % 3 + 1}' for i in range(n_rows)],
        'genomic_start_coord': [str(v) for v in starts],
        'genomic_end_coord': [str(v + 500) for v in starts],
        'junction_category': list(rng.choice(['known', 'novel'], n_rows)),
        'transcript_coord': ['NA'] * n_rows,
        'diff_to_Ref_start_site': _maybe_na(
            [str(v) for v in rng.integers(-40, 41, n_rows)], 0.2),
        'diff_to_Ref_end_site': _maybe_na(
            [str(v) for v in rng.integers(-40, 41, n_rows)], 0.2),
        'canonical': _maybe_na(list(rng.choice(['canonical', 'non_canonical'],
                                               n_rows)), 0.1),
        'total_coverage_unique': _maybe_na(
            [str(v) for v in rng.integers(0, 200, n_rows)], 0.5),
    }
    lines = ['\t'.join(columns)]
    lines += ['\t'.join(columns_data[c][i] for c in columns)
              for i in range(n_rows)]
    with open(path, 'w') as handle:
        handle.write('\n'.join(lines) + '\n')


def test_junction_blocks_match_pandas(tmp_path) -> None:
    """Same blocks, values, types and index as the pandas parser."""
    path = str(tmp_path / 'S1_junctions.txt')
    _write_junction_table(path, 3000, 5)
    columns = list(JXN_DTYPES)
    observed = list(_junction_blocks(path, columns, JXN_DTYPES))
    expected = list(_old_junction_blocks(path, columns, JXN_DTYPES))
    assert len(observed) == len(expected) == 4
    for new_block, old_block in zip(observed, expected):
        pd.testing.assert_frame_equal(new_block, old_block)


def test_offset_summaries_match_late_filter(tmp_path) -> None:
    """Same offset histograms and site medians as filtering at the end."""
    path = str(tmp_path / 'S1_junctions.txt')
    _write_junction_table(path, 3000, 9)
    columns = list(JXN_DTYPES)
    for block in _junction_blocks(path, columns, JXN_DTYPES):
        for window in (0, 15):
            pd.testing.assert_frame_equal(
                _summarize_jxn_offsets(block, 'S1', 'factor', 'A',
                                       window=window),
                _old_summarize_jxn_offsets(block, 'S1', 'factor', 'A',
                                           window=window))
            pd.testing.assert_frame_equal(
                _summarize_site_offsets(block, 'S1', 'factor', 'A',
                                        window=window),
                _old_summarize_site_offsets(block, 'S1', 'factor', 'A',
                                            window=window))


def test_merge_ref_genes_matches_merge() -> None:
    """Same table as the left merge, with and without novel genes."""
    ref_object = pd.DataFrame({'gene_id': ['g1', 'g2', 'g3', 'g4'],
                               'min_exon': [1, 3, 2, 1],
                               'flag_ref_monoexon': [1, 0, 0, 1]})
    ref_text = ref_object.astype({'gene_id': TEXT_DTYPE})
    for ref_DF, genes in (
            (ref_object, ['g1', 'g2', 'g3', 'g1', 'g4']),
            (ref_object, ['g1', None, 'novelGene_chr1_+_10_99', 'g3', 'g2']),
            (ref_text, ['g1', None, 'novelGene_chr1_+_10_99', 'g3', 'g2'])):
        class_DF = pd.DataFrame({
            'isoform': pd.array([f'r{i}' for i in range(len(genes))],
                                dtype=TEXT_DTYPE),
            'associated_gene': pd.array(genes, dtype=TEXT_DTYPE),
            'length': pd.array([100, None, 300, 400, 500], dtype='Int64')},
            index=[0, 1, 2, 3, 4])
        expected = merge_dfs(class_DF.copy(), ref_DF, 'associated_gene',
                             'gene_id', 'left')
        observed = merge_ref_genes(class_DF, ref_DF)
        pd.testing.assert_frame_equal(observed, expected)


def test_merge_ref_genes_repeated_gene() -> None:
    """A repeated reference gene falls back to the merge (rows repeated)."""
    ref_DF = pd.DataFrame({'gene_id': ['g1', 'g1'], 'min_exon': [1, 2],
                           'flag_ref_monoexon': [1, 0]})
    class_DF = pd.DataFrame({
        'isoform': pd.array(['r0', 'r1'], dtype=TEXT_DTYPE),
        'associated_gene': pd.array(['g1', 'g2'], dtype=TEXT_DTYPE)})
    expected = merge_dfs(class_DF.copy(), ref_DF, 'associated_gene',
                         'gene_id', 'left')
    pd.testing.assert_frame_equal(merge_ref_genes(class_DF, ref_DF),
                                  expected)
