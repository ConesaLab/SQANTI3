"""
test_corrected_bam.py

Unit tests for sort_and_index_alignment, which keeps the alignments of the
isoforms as a sorted, indexed BAM instead of the SAM.

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-07
"""
import os
import sys

import pysam

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.helpers import sort_and_index_alignment

# Records out of position order, and an unmapped one
RECORDS = ("read2\t0\tchr1\t500\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\n"
           "read3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"
           "read1\t16\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\n")


def write_sam(tmp_path, chr1_length: int) -> str:
    """Write a small SAM file with one genome sequence of the given length."""
    sam = tmp_path / "test_corrected.sam"
    sam.write_text(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:{chr1_length}\n" + RECORDS)
    result = str(sam)

    return result


def test_sorted_indexed_bam_replaces_sam(tmp_path):
    sam = write_sam(tmp_path, 1000)
    bam = str(tmp_path / "test_corrected.bam")
    sort_and_index_alignment(sam, bam, 1)
    assert not os.path.exists(sam)
    assert os.path.exists(bam + ".bai")
    with pysam.AlignmentFile(bam) as h:
        assert h.header.to_dict()["HD"]["SO"] == "coordinate"
        assert [r.query_name for r in h.fetch(until_eof=True)] == ["read1", "read2", "read3"]
        assert [r.query_name for r in h.fetch("chr1", 0, 200)] == ["read1"]


def test_csi_index_for_long_sequences(tmp_path):
    # BAI indexes cannot hold positions beyond 2^29 - 1 (e.g. some plant chromosomes)
    sam = write_sam(tmp_path, 2**29 + 1)
    bam = str(tmp_path / "test_corrected.bam")
    sort_and_index_alignment(sam, bam, 1)
    assert os.path.exists(bam + ".csi")
    assert not os.path.exists(bam + ".bai")
