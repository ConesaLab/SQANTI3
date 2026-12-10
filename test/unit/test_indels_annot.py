"""
test_indels_annot.py

Unit tests for calc_indels_from_sam: the indels, the junctions near them
and the indels table are those of the previous implementation (one read
and one indel at a time, kept here as the reference, with the CIGAR
operations that consume the reference corrected) on alignments with
random CIGARs, and '='/'X' and P operations place them as M does.

Version: 1.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-10
"""

import os
import random
import sys
from collections import Counter, defaultdict
from csv import DictWriter

import pysam
import pytest
from bx.intervals import Interval

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.utilities import indels_annot  # noqa: E402
from src.utilities.indels_annot import (  # noqa: E402
    FIELDS_INDEL, MAX_DIST_FROM_JUNC, calc_indels_from_sam)

# Codes of the CIGAR operations that consume the reference (M, D, N, =, X).
REF_ADVANCING_OPS = frozenset((0, 2, 3, 7, 8))
# Alignments written to the random SAM.
N_ALIGNMENTS = 600
# Flags of the alignments: primary, reverse, unmapped, secondary, supplementary.
FLAGS = [0, 0, 0, 16, 16, 4, 256, 2048]


def _reference_indels(samFile, write_table=True):
    """
    Given an aligned SAM file, calculate indel statistics.
    :param samFile: aligned SAM file
    :param write_table: write the indels table <samFile without extension>_indels.txt
    :return: indelsJunc (dict of pbid --> list of junctions near indel), indelsTotal (dict of pbid --> total indels count)
    """
    sam = pysam.AlignmentFile(samFile, "r")
    fhandle = None
    fout = None
    if write_table:
        out_file = samFile[:samFile.rfind('.')]+"_indels.txt"
        fhandle = open(out_file, "w")
        fout = DictWriter(fhandle, fieldnames=FIELDS_INDEL, delimiter='\t')
        fout.writeheader()

    indelsJunc = defaultdict(lambda: [])
    indelsTotal = Counter()


    for read in sam.fetch():
        # Only primary alignments, otherwise indels of split alignments add up under one isoform (issue #216)
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        ## One pass over the CIGAR collects the splice junctions (donor, acceptor) and the
        ## indels (0-based start, 1-based end, length, CIGAR code); long reads carry tens of
        ## indels each, so this loop runs over every read and is kept to integer operations
        pos_start = read.pos # 0-based start
        spliceSites = []
        indels = []
        for (cigarType,cigarLength) in read.cigar:
            if cigarType == 1: # insertion
                indels.append((pos_start, pos_start + 1, cigarLength, cigarType))
            elif cigarType in REF_ADVANCING_OPS:
                pos_end = pos_start + cigarLength # 1-based end
                if cigarType == 2: # deletion
                    indels.append((pos_start, pos_end, cigarLength, cigarType))
                elif cigarType == 3: # skip (intron)
                    spliceSites.append((pos_start, pos_end))
                pos_start = pos_end

        ## comparing indels with splice junctions and writing information
        if indels:
            name = str(read.query_name).split("|")[0]
            # indels in the sequence
            indelsTotal[name] += len(indels)
            # list of splice junctions (Interval(donor, acceptor))
            spliceIntervals = [Interval(start, end) for (start, end) in spliceSites]

        for (pos_indel, pos_end_indel, cigarLength, cigarType) in indels:
            # indels near splice sites: abs(x) < MAX_DIST_FROM_JUNC for each distance
            spliceSitesNearIndel = [
                sj for sj, (start, end) in zip(spliceIntervals, spliceSites)
                if (-MAX_DIST_FROM_JUNC < pos_indel - start < MAX_DIST_FROM_JUNC
                    or -MAX_DIST_FROM_JUNC < pos_indel - end + 1 < MAX_DIST_FROM_JUNC
                    or -MAX_DIST_FROM_JUNC < pos_end_indel - 1 - start < MAX_DIST_FROM_JUNC
                    or -MAX_DIST_FROM_JUNC < pos_end_indel - end < MAX_DIST_FROM_JUNC)]
            if spliceSitesNearIndel:
                indelsJunc[name].extend(spliceSitesNearIndel)

            if fout is not None:
                rec = {'isoform': name,
                       'indelStart': pos_indel + 1, # make start 1-based
                       'indelEnd': pos_end_indel,
                       'nt': cigarLength,
                       'nearJunction': "FALSE",
                       'junctionStart': 'NA',
                       'junctionEnd': 'NA',
                       'indelType': 'insertion' if cigarType == 1 else 'deletion'}
                if len(spliceSitesNearIndel)==0:
                    fout.writerow(rec)
                else:
                    rec['nearJunction'] = 'TRUE'
                    for sj in spliceSitesNearIndel:
                        rec['junctionStart'] = sj.start + 1  # make start now 1-based
                        rec['junctionEnd'] = sj.end          # end is already 1-based
                        fout.writerow(rec)

    sam.close()
    if fhandle is not None:
        fhandle.close()
    return dict(indelsJunc), indelsTotal



def _random_cigar(rng: random.Random) -> str:
    """Build a CIGAR with exons, introns and indels, often next to them.

    Args:
        rng: Random generator.

    Returns:
        CIGAR string.
    """
    parts = []
    if rng.random() < 0.3:
        parts.append(f"{rng.randint(1, 50)}{rng.choice('SH')}")
    for exon in range(rng.randint(1, 6)):
        if exon:
            parts.append(f"{rng.randint(0, 3000)}N")
        for _ in range(rng.randint(1, 5)):
            # Short match blocks put indels within MAX_DIST_FROM_JUNC of the
            # junctions, long ones far from them
            parts.append(f"{rng.choice([1, 3, 8, 9, 10, 11, 12, 40, 300])}"
                         f"{rng.choice('MMM=X')}")
            if rng.random() < 0.6:
                parts.append(f"{rng.randint(1, 15)}{rng.choice('IDDP')}")
    if rng.random() < 0.3:
        parts.append(f"{rng.randint(1, 50)}{rng.choice('SH')}")
    result = "".join(parts)

    return result


def _random_sam(path: str, seed: int) -> None:
    """Write a SAM of random alignments on one chromosome.

    Args:
        path: SAM file to write.
        seed: Seed of the random generator.
    """
    rng = random.Random(seed)
    with open(path, "w") as out:
        out.write("@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:chr1\tLN:100000000\n")
        for i in range(N_ALIGNMENTS):
            flag = rng.choice(FLAGS)
            # Some names repeat, some carry a '|' suffix
            name = f"read{rng.randint(0, N_ALIGNMENTS // 2)}"
            if rng.random() < 0.2:
                name += f"|{i}"
            if flag == 4:
                out.write(f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n")
            else:
                pos = rng.randint(1, 90_000_000)
                cigar = _random_cigar(rng)
                out.write(f"{name}\t{flag}\tchr1\t{pos}\t60\t{cigar}"
                          f"\t*\t0\t0\t*\t*\n")


@pytest.mark.parametrize("seed", [1, 2, 3])
@pytest.mark.parametrize("batch", [7, 50_000])
def test_same_as_reference(tmp_path, monkeypatch, seed, batch):
    monkeypatch.setattr(indels_annot, "INDEL_BATCH", batch)
    new_sam = str(tmp_path / "new.sam")
    old_sam = str(tmp_path / "old.sam")
    _random_sam(new_sam, seed)
    _random_sam(old_sam, seed)
    new_junc, new_total = calc_indels_from_sam(new_sam)
    old_junc, old_total = _reference_indels(old_sam)
    assert list(new_total.items()) == list(old_total.items())
    assert all(isinstance(n, int) for n in new_total.values())
    as_pairs = lambda junc: [(k, [(i.start, i.end) for i in v]) for k, v in junc.items()]
    assert as_pairs(new_junc) == as_pairs(old_junc)
    assert any(old_junc.values())
    with open(tmp_path / "new_indels.txt", "rb") as new, \
            open(tmp_path / "old_indels.txt", "rb") as old:
        assert new.read() == old.read()


def test_no_indels(tmp_path):
    sam = str(tmp_path / "plain.sam")
    with open(sam, "w") as out:
        out.write("@SQ\tSN:chr1\tLN:100000\n")
        out.write("r1\t0\tchr1\t100\t60\t50M200N50M\t*\t0\t0\t*\t*\n")
        out.write("r2\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n")
    junc, total = calc_indels_from_sam(sam, write_table=False)
    assert junc == {} and total == Counter()


def test_eqx_and_padding_as_match(tmp_path):
    """'='/'X' advance along the reference as M does, P does not."""
    sam = str(tmp_path / "eqx.sam")
    with open(sam, "w") as out:
        out.write("@SQ\tSN:chr1\tLN:100000\n")
        out.write("m\t0\tchr1\t101\t60\t20M3D5M100N30M\t*\t0\t0\t*\t*\n")
        out.write("e\t0\tchr1\t101\t60\t15=5X3D5=100N30X\t*\t0\t0\t*\t*\n")
        out.write("p\t0\tchr1\t101\t60\t20M2P3D5M100N30M\t*\t0\t0\t*\t*\n")
    junc, total = calc_indels_from_sam(sam)
    # Deletion at 0-based 120-123, junction from 128 (donor) to 228
    assert {k: [(i.start, i.end) for i in v] for k, v in junc.items()} == {
        "m": [(128, 228)], "e": [(128, 228)], "p": [(128, 228)]}
    assert total == Counter({"m": 1, "e": 1, "p": 1})
    with open(tmp_path / "eqx_indels.txt") as table:
        rows = [line.rstrip("\r\n").split("\t")[1:] for line in table][1:]
    assert rows == [["121", "123", "3", "TRUE", "129", "228", "deletion"]] * 3
