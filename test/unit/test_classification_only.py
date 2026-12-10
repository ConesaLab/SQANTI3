"""Tests for --classification_only of SQANTI3 QC."""
import io
import os
import sys
from csv import DictReader
from types import SimpleNamespace

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.helpers import needs_corrected_fasta
from src.qc_classes import myQueryTranscripts
from src.qc_computations import isoforms_junctions
from src.qc_output import JunctionRows, JunctionWriter

FIELDS = ['isoform', 'junction_number', 'chrom', 'strand', 'genomic_start_coord',
          'genomic_end_coord', 'canonical', 'bite_junction', 'indel_near_junct',
          'sample_with_cov', 'total_coverage_unique']


def junction_rows(with_cov):
    """Rows as write_junction_info builds them (numbers as int, NA as str)."""
    rows = []
    for k, (d, a, canonical, bite, cov) in enumerate([
            (100, 200, 'canonical', 'FALSE', 5),
            (300, 350, 'non_canonical', 'TRUE', 2),
            (400, 900, 'canonical', 'FALSE', 9)]):
        rows.append({'isoform': 'PB.1.1', 'junction_number': f"junction_{k + 1}",
                     'chrom': 'chr1', 'strand': '+', 'genomic_start_coord': d + 1,
                     'genomic_end_coord': a, 'canonical': canonical, 'bite_junction': bite,
                     'indel_near_junct': 'NA',
                     'sample_with_cov': 1 if with_cov else 'NA',
                     'total_coverage_unique': cov if with_cov else 'NA'})
    return rows


def summary(isoform):
    """Junction columns of an isoform."""
    result = (isoform.all_canonical, isoform.bite, isoform.min_intron_length,
              isoform.n_indels_junc, isoform.min_sample_cov, isoform.min_cov,
              isoform.min_cov_pos, isoform.sd_cov)
    return result


def test_rows_in_memory_give_same_columns_as_table():
    """Summarising the rows kept in memory gives the same columns as
    reading them back from the junction table."""
    for with_cov in (False, True):
        rows = junction_rows(with_cov)
        handle = io.StringIO()
        table = JunctionWriter(handle, fieldnames=FIELDS)
        table.writeheader()
        memory = JunctionRows()
        for row in rows:
            table.writerow(row)
            memory.writerow(row)
        handle.seek(0)
        from_table = {'PB.1.1': myQueryTranscripts(isoform='PB.1.1')}
        from_memory = {'PB.1.1': myQueryTranscripts(isoform='PB.1.1')}
        isoforms_junctions(from_table, DictReader(handle, delimiter='\t'))
        isoforms_junctions(from_memory, memory)
        assert summary(from_memory['PB.1.1']) == summary(from_table['PB.1.1'])
        assert from_memory['PB.1.1'].all_canonical == 'non_canonical'
        assert from_memory['PB.1.1'].min_intron_length == 50


def test_needs_corrected_fasta():
    """The corrected FASTA is skipped only with --classification_only and
    when Kallisto does not need it."""
    def args(classification_only, short_reads=None, expression=None):
        return SimpleNamespace(classification_only=classification_only,
                               short_reads=short_reads, expression=expression)
    assert needs_corrected_fasta(args(False))
    assert not needs_corrected_fasta(args(True))
    assert needs_corrected_fasta(args(True, short_reads='sr.fofn'))
    assert not needs_corrected_fasta(args(True, short_reads='sr.fofn',
                                          expression='exp.tsv'))


def test_junction_rows_reads_only_the_ranges_of_the_group(tmp_path):
    """Lines of the chosen chromosomes, with universal newlines, as the whole-group read did."""
    from src.classification_main import junction_rows as rows_of_ranges
    path = tmp_path / "junctions.txt_tmp"
    chroms = {'chr1': ['a\t1\r\n', 'b\t2\r\n'], 'chr2': ['c\t3\r\n'], 'chr3': ['d\t4\r\n']}
    ranges = {}
    with open(path, 'wb') as handle:
        for chrom, lines in chroms.items():
            start = handle.tell()
            handle.write(''.join(lines).encode())
            ranges[chrom] = [(start, handle.tell())]
    group = [ranges['chr1'], ranges['chr3']]

    content = path.read_bytes()
    expected = list(io.StringIO(b''.join(content[s:e] for r in group for s, e in r).decode(),
                                newline=None))
    assert list(rows_of_ranges(str(path), group)) == expected == ['a\t1\n', 'b\t2\n', 'd\t4\n']
