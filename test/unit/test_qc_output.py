"""Tests for the omitted isoforms and isoform hits outputs of SQANTI3 QC."""
import os
import sys
from csv import DictReader

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.helpers import get_isoform_hits_name, get_omitted_name
from src.qc_classes import myQueryTranscripts
from src.qc_output import (
    append_isoform_hit, write_isoform_hits, write_omitted_isoforms
)

HITS_HEADER = ['Isoform', 'Isoform_length', 'Isoform_exon_number', 'Hit',
               'Hit_length', 'Hit_exon_number', 'Match', 'Diff_to_TSS',
               'Diff_to_TTS', 'Matching_type']


def make_isoform(name, chrom, ref_length, transcripts=None):
    """Build a query isoform with the fields these outputs use."""
    iso = myQueryTranscripts(isoform=name, chrom=chrom, ref_length=ref_length)
    iso.genes = ['GENE1']
    iso.transcripts = transcripts or []
    return iso


def read_tsv(path):
    """Read a tab-separated file into a list of dicts."""
    with open(path) as h:
        rows = list(DictReader(h, delimiter='\t'))
    return rows


def test_omitted_isoforms_short_reference(tmp_path):
    """Isoforms whose reference is short go to their own file and leave
    the dict; novel isoforms (no reference length) stay."""
    isoforms_info = {
        'PB.2.1': make_isoform('PB.2.1', 'chr2', 150),
        'PB.1.1': make_isoform('PB.1.1', 'chr1', 5000),
        'PB.1.2': make_isoform('PB.1.2', 'chr1', 200),
        'PB.3.1': make_isoform('PB.3.1', 'chr1', None),
    }
    result = write_omitted_isoforms(isoforms_info, str(tmp_path), 'test',
                                    200, False)
    assert sorted(result) == ['PB.1.1', 'PB.3.1']
    rows = read_tsv(get_omitted_name(str(tmp_path), 'test'))
    assert [r['isoform'] for r in rows] == ['PB.1.2', 'PB.2.1']


def test_omitted_isoforms_none_omitted(tmp_path):
    """The omitted file is written with its header when nothing is
    omitted."""
    isoforms_info = {'PB.1.1': make_isoform('PB.1.1', 'chr1', 5000)}
    result = write_omitted_isoforms(isoforms_info, str(tmp_path), 'test',
                                    200, False)
    assert list(result) == ['PB.1.1']
    with open(get_omitted_name(str(tmp_path), 'test')) as h:
        lines = h.read().splitlines()
    assert len(lines) == 1
    assert lines[0].startswith('isoform\tchrom')


def test_omitted_isoforms_disabled(tmp_path):
    """Nothing is written or removed when min_ref_len is 0."""
    isoforms_info = {'PB.1.1': make_isoform('PB.1.1', 'chr1', 150)}
    result = write_omitted_isoforms(isoforms_info, str(tmp_path), 'test',
                                    0, False)
    assert list(result) == ['PB.1.1']
    assert not os.path.exists(get_omitted_name(str(tmp_path), 'test'))


def test_isoform_hits(tmp_path):
    """Hits appended during classification end up sorted in the final
    file, with the hit of the assigned transcript marked as primary."""
    hits_name = get_isoform_hits_name(str(tmp_path), 'test')
    with open(hits_name + '_tmp', 'w') as h:
        h.write('\t'.join(HITS_HEADER) + '\n')
    append_isoform_hit(hits_name, ['PB.2.1', 900, 3, 'ENST2', 1000, 3,
                                   'FSM', 10, -5, ''])
    append_isoform_hit(hits_name, ['PB.1.1', 500, 2, 'ENST1B', 700, 2,
                                   'ISM', 0, 0, ''])
    append_isoform_hit(hits_name, ['PB.1.1', 500, 2, 'ENST1A', 600, 2,
                                   'FSM', 0, 0, ''])
    isoforms_info = {
        'PB.1.1': make_isoform('PB.1.1', 'chr1', 600, ['ENST1A']),
        'PB.2.1': make_isoform('PB.2.1', 'chr1', 1000, ['ENST2']),
    }
    write_isoform_hits(str(tmp_path), 'test', isoforms_info)
    rows = read_tsv(hits_name)
    assert [(r['Isoform'], r['Hit'], r['Matching_type']) for r in rows] == [
        ('PB.1.1', 'ENST1B', 'secondary'),
        ('PB.1.1', 'ENST1A', 'primary'),
        ('PB.2.1', 'ENST2', 'primary'),
    ]
    assert not os.path.exists(hits_name + '_tmp')
