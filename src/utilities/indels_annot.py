#!/usr/bin/env python

import pysam
from collections import defaultdict, Counter
from csv import DictReader, DictWriter, writer

import numpy as np
from bx.intervals import Interval

"""
pysam cigar type:
http://pysam.readthedocs.io/en/latest/api.html#pysam.AlignedSegment.cigartuples

M	BAM_CMATCH	0
I	BAM_CINS	1
D	BAM_CDEL	2
N	BAM_CREF_SKIP	3
S	BAM_CSOFT_CLIP	4
H	BAM_CHARD_CLIP	5
P	BAM_CPAD	6
=	BAM_CEQUAL	7
X	BAM_CDIFF	8
B	BAM_CBACK	9
"""

MAX_DIST_FROM_JUNC = 10 # maximum distance from junction in which we label "indel near junction"
FIELDS_INDEL = ['isoform', 'indelStart', 'indelEnd', 'nt', 'nearJunction', 'junctionStart', 'junctionEnd', 'indelType']
# CIGAR operations that consume the reference (SAM specification): M, D, N, '=' and 'X'.
# P and B do not; taking them, and not '=' and 'X', as the earlier code did, shifted the
# indels and junctions of alignments written with '='/'X' (minimap2 --eqx, pbmm2) away
# from the junctions of the genePred, so that no indel was ever near a junction
REF_ADVANCING_OPS = b"MDN=X"
# Alignments whose CIGARs are parsed together, with numpy (more per batch is not faster,
# and the arrays and table rows of a batch are held at once)
INDEL_BATCH = 10_000
# Offset of the reference coordinates in the keys of _near_junctions, so that a
# coordinate minus MAX_DIST_FROM_JUNC stays positive, and the factor of the read index
KEY_SHIFT = MAX_DIST_FROM_JUNC + 1
KEY_READ = 1 << 40


def _parse_cigars(cigars):
    """
    Operations of a batch of CIGAR strings, parsed with numpy.

    :param cigars: CIGAR strings (str), one per alignment
    :return: (read, length, op): for every operation, in order, the index of its
        alignment, its length and its letter (ASCII code)
    """
    data = np.frombuffer(("\n".join(cigars) + "\n").encode(), dtype=np.uint8)
    is_digit = (data >= ord("0")) & (data <= ord("9"))
    newlines = np.flatnonzero(data == ord("\n"))
    non_digits = np.flatnonzero(~is_digit)
    ops = np.flatnonzero(~is_digit & (data != ord("\n")))
    # The digits of an operation run from the previous non-digit byte to its letter
    rank = np.searchsorted(non_digits, ops)
    first = np.where(rank > 0, non_digits[rank - 1], -1) + 1
    n_digits = ops - first
    length = np.zeros(len(ops), dtype=np.int64)
    for k in range(int(n_digits.max()) if len(ops) else 0):
        has = n_digits > k
        length[has] = length[has] * 10 + (data[first[has] + k] - ord("0"))
    read = np.searchsorted(newlines, ops)
    return read, length, data[ops]


def _near_junctions(ind_read, ind_start, ind_end, jxn_read, jxn_start, jxn_end):
    """
    Pairs of an indel and a junction of the same alignment that are near each other: an
    end of one within MAX_DIST_FROM_JUNC of an end of the other, as calc_indels_from_sam
    compares them.

    Only the junctions with end > indel start - MAX_DIST_FROM_JUNC and start < indel end +
    MAX_DIST_FROM_JUNC can be near; the junctions of an alignment are sorted by start and
    by end, so they are a range of each table, found with searchsorted.

    :param ind_read, ind_start, ind_end: alignment, 0-based start and end of each indel
    :param jxn_read, jxn_start, jxn_end: alignment, 0-based start (donor) and end of each
        junction, in alignment order
    :return: (indel, junction) indices of the pairs, by indel and then by junction
    """
    key_start = jxn_read * KEY_READ + jxn_start + KEY_SHIFT
    key_end = jxn_read * KEY_READ + jxn_end + KEY_SHIFT
    lo = np.searchsorted(key_end, ind_read * KEY_READ + ind_start - MAX_DIST_FROM_JUNC + KEY_SHIFT,
                         side='right')
    hi = np.searchsorted(key_start, ind_read * KEY_READ + ind_end + MAX_DIST_FROM_JUNC + KEY_SHIFT,
                         side='left')
    n_candidates = np.maximum(hi - lo, 0)
    indel = np.repeat(np.arange(len(ind_read)), n_candidates)
    jxn = lo[indel] + np.arange(len(indel)) - np.repeat(np.cumsum(n_candidates) - n_candidates,
                                                        n_candidates)
    p, q = ind_start[indel], ind_end[indel]
    s, e = jxn_start[jxn], jxn_end[jxn]
    m = MAX_DIST_FROM_JUNC
    near = ((np.abs(p - s) < m) | (np.abs(p - e + 1) < m)
            | (np.abs(q - 1 - s) < m) | (np.abs(q - e) < m))
    return indel[near], jxn[near]


def _batch_indels(names, starts, cigars, indelsJunc, indelsTotal, fout):
    """
    Add the indels of a batch of primary alignments to indelsJunc and indelsTotal, and
    write their rows of the indels table.

    :param names: isoform of each alignment (query name before '|')
    :param starts: 0-based reference start of each alignment
    :param cigars: CIGAR string of each alignment
    :param indelsJunc: dict of isoform --> list of junctions near indel (Interval), updated
    :param indelsTotal: Counter of isoform --> number of indels, updated
    :param fout: csv writer of the indels table, or None
    """
    read, length, op = _parse_cigars(cigars)
    advance = np.where(np.isin(op, np.frombuffer(REF_ADVANCING_OPS, dtype=np.uint8)), length, 0)
    # Reference position before each operation: start of its alignment plus what the
    # earlier operations of the alignment advance
    done = np.cumsum(advance) - advance
    first_op = np.searchsorted(read, np.arange(len(names)))
    first_done = np.append(done, 0)[first_op]
    position = np.asarray(starts, dtype=np.int64)[read] + done - first_done[read]
    is_ins = op == ord("I")
    is_del = op == ord("D")
    is_indel = is_ins | is_del
    ind_read = read[is_indel]
    ind_start = position[is_indel]
    ind_end = np.where(is_ins[is_indel], ind_start + 1, ind_start + length[is_indel])
    is_jxn = op == ord("N")
    jxn_read = read[is_jxn]
    jxn_start = position[is_jxn]
    jxn_end = jxn_start + length[is_jxn]
    pair_ind, pair_jxn = _near_junctions(ind_read, ind_start, ind_end, jxn_read, jxn_start,
                                         jxn_end)

    n_indels = np.bincount(ind_read, minlength=len(names))
    for k, n in zip(np.flatnonzero(n_indels).tolist(), n_indels[n_indels > 0].tolist()):
        indelsTotal[names[k]] += n
    # One Interval per junction, shared by the indels near it, as the per-read loop did: an
    # Interval per pair held about 1.5 GB more over the 4 chunks of a sample of 17.8 M reads,
    # as indelsJunc is kept for the whole classification
    near_jxn, pair_slot = np.unique(pair_jxn, return_inverse=True)
    intervals = [Interval(s, e) for s, e in zip(jxn_start[near_jxn].tolist(),
                                                jxn_end[near_jxn].tolist())]
    for k, slot in zip(ind_read[pair_ind].tolist(), pair_slot.tolist()):
        indelsJunc[names[k]].append(intervals[slot])

    if fout is not None:
        # One row per indel without a junction near it, one per junction near it otherwise,
        # by indel and then by junction
        near_count = np.bincount(pair_ind, minlength=len(ind_read))
        lone = np.flatnonzero(near_count == 0)
        row_ind = np.concatenate([pair_ind, lone])
        row_jxn = np.concatenate([pair_jxn, np.full(len(lone), -1)])
        order = np.argsort(row_ind, kind='stable')
        row_ind, row_jxn = row_ind[order], row_jxn[order]
        has_jxn = row_jxn >= 0
        jxn_from = np.full(len(row_ind), 'NA', dtype=object)
        jxn_to = np.full(len(row_ind), 'NA', dtype=object)
        jxn_from[has_jxn] = (jxn_start[row_jxn[has_jxn]] + 1).tolist() # make start 1-based
        jxn_to[has_jxn] = jxn_end[row_jxn[has_jxn]].tolist()           # end is already 1-based
        row_names = np.asarray(names, dtype=object)[ind_read[row_ind]]
        fout.writerows(zip(row_names.tolist(),
                           (ind_start[row_ind] + 1).tolist(), # make start 1-based
                           ind_end[row_ind].tolist(),
                           length[is_indel][row_ind].tolist(),
                           np.where(has_jxn, 'TRUE', 'FALSE').tolist(),
                           jxn_from.tolist(), jxn_to.tolist(),
                           np.where(is_ins[is_indel][row_ind], 'insertion', 'deletion').tolist()))


def calc_indels_from_sam(samFile, write_table=True):
    """
    Given an aligned SAM file, calculate indel statistics.

    The CIGARs of INDEL_BATCH primary alignments at a time are parsed and compared with
    numpy (_batch_indels): long reads carry tens of indels each, and checking every indel
    against every junction of its read one at a time took most of the time of this step.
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
        DictWriter(fhandle, fieldnames=FIELDS_INDEL, delimiter='\t').writeheader()
        # The rows are those that DictWriter writes, in the same dialect
        fout = writer(fhandle, delimiter='\t')

    indelsJunc = defaultdict(lambda: [])
    indelsTotal = Counter()

    names, starts, cigars = [], [], []
    for read in sam.fetch():
        # Only primary alignments, otherwise indels of split alignments add up under one isoform (issue #216)
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        names.append(str(read.query_name).split("|")[0])
        starts.append(read.pos) # 0-based start
        cigars.append(read.cigarstring or "")
        if len(names) == INDEL_BATCH:
            _batch_indels(names, starts, cigars, indelsJunc, indelsTotal, fout)
            names, starts, cigars = [], [], []
    if names:
        _batch_indels(names, starts, cigars, indelsJunc, indelsTotal, fout)

    sam.close()
    if fhandle is not None:
        fhandle.close()
    return dict(indelsJunc), indelsTotal


if __name__ == "__main__":
    import sys
    calc_indels_from_sam(sys.argv[1])