import io
import os
import sys
from csv import DictWriter

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), '../..'))
sys.path.insert(0, main_path)
from src.qc_output import JunctionWriter


def test_junction_writer_matches_dictwriter():
    fields = ['isoform', 'junction_number', 'diff_to_Ref_start_site', 'splice_site', 'sample_unique']
    rows = [{'isoform': 'PB.1.1', 'junction_number': 'junction_1', 'diff_to_Ref_start_site': 0,
             'splice_site': 'GTAG', 'sample_unique': '3'},
            {'isoform': 'PB.1.2', 'junction_number': 'junction_2', 'diff_to_Ref_start_site': 'NA',
             'splice_site': 'GC\tAG'},
            {'isoform': 'PB.2', 'junction_number': 'junction_1', 'diff_to_Ref_start_site': float('nan'),
             'splice_site': 'AT"AC', 'sample_unique': ''}]
    expected, written = io.StringIO(), io.StringIO()
    dict_writer = DictWriter(expected, fieldnames=fields, delimiter='\t')
    junction_writer = JunctionWriter(written, fieldnames=fields, delimiter='\t')
    dict_writer.writeheader()
    junction_writer.writeheader()
    for row in rows:
        dict_writer.writerow(row)
        junction_writer.writerow(row)
    assert written.getvalue() == expected.getvalue()
