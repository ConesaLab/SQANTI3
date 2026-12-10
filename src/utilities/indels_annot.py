#!/usr/bin/env python

import pysam
from collections import defaultdict, Counter
from csv import DictReader, DictWriter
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
# Codes of the CIGAR operations that consume the reference (M, D, N, =, X), as in the SAM
# specification: '='/'X' alignments (pbmm2, minimap2 --eqx) are placed as M ones
REF_ADVANCING_OPS = frozenset((0, 2, 3, 7, 8))


def calc_indels_from_sam(samFile, write_table=True):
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


if __name__ == "__main__":
    import sys
    calc_indels_from_sam(sys.argv[1])