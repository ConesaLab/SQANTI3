from bx.intervals import IntervalTree

def calc_overlap(s1, e1, s2, e2):
    """returns the overlap between two intervals"""
    if s1=='NA' or s2=='NA': return 0
    if s1 > s2:
        s1, e1, s2, e2 = s2, e2, s1, e1
    return max(0, min(e1,e2)-max(s1,s2) + 1) # Wouldn't this need a +1?

def splice_site_set(query_exons):
    """Set of the exon starts and ends of a query, for calc_splicesite_agreement"""
    return set(site for exon in query_exons for site in (exon.start, exon.end))

def calc_splicesite_agreement(query_exons, ref_exons, q_sites=None, ref_record=None):
    """
    Determines the number of splice sites that agree between query and reference.
    q_sites, the splice_site_set of the query, can be given instead of query_exons when the
    same query is compared with many references, and the reference genePredRecord instead
    of ref_exons: its exonStarts and exonEnds hold the same coordinates as its exons and are
    counted without building an object per site.
    """
    if q_sites is None:
        q_sites = splice_site_set(query_exons)
    if ref_record is not None:
        agreement = (sum(map(q_sites.__contains__, ref_record.exonStarts))
                     + sum(map(q_sites.__contains__, ref_record.exonEnds)))
    else:
        agreement = sum(1 for exon in ref_exons for site in (exon.start, exon.end) if site in q_sites)
    return agreement

def merged_exon_ranges(query_exons):
    """
    Query exons sorted and merged into disjoint [start, end] ranges, for calc_exon_overlap.
    Interval arithmetic instead of base-by-base sets: the query exons are merged so a base
    shared by two of them still counts once.
    """
    query_ranges = []
    for start, end in sorted((e.start, e.end) for e in query_exons):
        if query_ranges and start <= query_ranges[-1][1]:
            query_ranges[-1][1] = max(query_ranges[-1][1], end)
        else:
            query_ranges.append([start, end])
    return query_ranges

def calc_exon_overlap(query_exons, ref_exons, query_ranges=None, ref_record=None):
    """
    Determines the number of bases that overlap between query and reference.
    query_ranges, the merged_exon_ranges of the query, can be given instead of query_exons
    when the same query is compared with many references, and the reference genePredRecord
    instead of ref_exons (its exonStarts and exonEnds hold the coordinates of its exons).
    """
    if query_ranges is None:
        query_ranges = merged_exon_ranges(query_exons)
    if ref_record is not None:
        ref_ranges = sorted(zip(ref_record.exonStarts, ref_record.exonEnds))
    else:
        ref_ranges = sorted((e.start, e.end) for e in ref_exons)
    # One sweep over both lists sorted by start instead of every pair: the
    # merged ranges are disjoint, so a range that ends before a reference
    # exon starts cannot overlap any later reference exon either
    overlap = 0
    first = 0
    n_ranges = len(query_ranges)
    for ref_start, ref_end in ref_ranges:
        while first < n_ranges and query_ranges[first][1] <= ref_start:
            first += 1
        i = first
        while i < n_ranges and query_ranges[i][0] < ref_end:
            overlap += (min(ref_end, query_ranges[i][1])
                        - max(ref_start, query_ranges[i][0]))
            i += 1
    return overlap

def _exonic_len_between(exons, a, b):
    """
    Calculate the actual (spliced) length between two genomic coordinates
    using the provided exon structure.
    """
    if a == b:
        return 0
    lo, hi = sorted([a, b])
    return sum(max(0, min(e.end, hi) - max(e.start, lo)) for e in exons)

def _signed_spliced_delta(signed_genomic_delta, query_exons, ref_exons, q_coord, r_coord):
    """
    Calculate the spliced delta between transcript coordinates.
    Uses the exon structure of the extending transcript to measure real distance.
    Maintains the sign logic: positive = elongation, negative = shortening.
    """
    if signed_genomic_delta == 0:
        return 0
    
    # if delta > 0, the query extends past reference, so we measure along the query's exons.
    # if delta < 0, the reference extends past query, so we measure along the reference's exons.
    exons = query_exons if signed_genomic_delta > 0 else ref_exons
    dist = _exonic_len_between(exons, q_coord, r_coord)
    
    return dist if signed_genomic_delta > 0 else -dist

def get_diff_tss_tts(trec, ref):
    """
    Calculate the differences between the Transcript Start Site (TSS) and 
    Transcript Termination Site (TTS) of two transcripts.

    For positive strand transcripts:
    - TSS is the difference between the reference's start and the transcript's start.
    - TTS is the difference between the transcript's end and the reference's end.
    Positive values indicate elongation, negative values indicate shortening.

    For negative strand transcripts:
    - The start and end are reversed (i.e., `start` corresponds to the `end` in positive strand, and vice versa).
    - TTS is calculated as the difference between the reference's start and the transcript's start.
    - TSS is the difference between the transcript's end and the reference's end.
    Again, positive values indicate elongation, negative values indicate shortening.

    Parameters:
    - trec: The transcript object representing the query transcript.
    - ref: The reference transcript object.

    Returns:
    - diff_tss: Spliced difference in start sites (positive=elongation, negative=shortening)
    - diff_tts: Spliced difference in termination sites (positive=elongation, negative=shortening)
    - diff_tss_genomic: Genomic difference in start sites
    - diff_tts_genomic: Genomic difference in termination sites
    """
    if trec.strand == '+':
        diff_tss_genomic = ref.txStart - trec.txStart
        diff_tts_genomic = trec.txEnd  - ref.txEnd
        
        diff_tss = _signed_spliced_delta(diff_tss_genomic, trec.exons, ref.exons, trec.txStart, ref.txStart)
        diff_tts = _signed_spliced_delta(diff_tts_genomic, trec.exons, ref.exons, trec.txEnd, ref.txEnd)
    else:
        diff_tts_genomic = ref.txStart - trec.txStart
        diff_tss_genomic = trec.txEnd  - ref.txEnd
        
        diff_tts = _signed_spliced_delta(diff_tts_genomic, trec.exons, ref.exons, trec.txStart, ref.txStart)
        diff_tss = _signed_spliced_delta(diff_tss_genomic, trec.exons, ref.exons, trec.txEnd, ref.txEnd)
        
    return diff_tss, diff_tts, diff_tss_genomic, diff_tts_genomic


def get_gene_diff_tss_tts(isoform_hit,trec,start_ends_by_gene):
    """
    Calculate the nearest transcription start site (TSS) and transcription termination site (TTS) 
    differences for a given isoform hit relative to all isoforms of the gene.

    Args:
        isoform_hit: An object representing the isoform hit, which contains information about 
                        the genes it hits and their start/end sites.
        trec: The transcript record object representing the query transcript.
        start_ends_by_gene: A dictionary containing the start and end sites for all isoforms of a gene.

    Modifies:
        isoform_hit: Updates the `diff_to_gene_TSS` and `diff_to_gene_TTS` attributes with the nearest 
                        TSS and TTS differences, respectively. If no valid difference is found, 
                        the attribute is set to 'NA'.
    """
    # now that we know the reference (isoform) it hits
    # add the nearest start/end site for that gene (all isoforms of the gene)
    nearest_start_diff, nearest_end_diff = float('inf'), float('inf')
    for ref_gene in isoform_hit.genes:
        for x in start_ends_by_gene[ref_gene]['begin']:
            d =  x - trec.txStart
            if abs(d) < abs(nearest_start_diff):
                nearest_start_diff = d
        for x in start_ends_by_gene[ref_gene]['end']:
            d = trec.txEnd - x
            if abs(d) < abs(nearest_end_diff):
                nearest_end_diff = d

    if trec.strand == '+':
        isoform_hit.diff_to_gene_TSS = nearest_start_diff if nearest_start_diff!=float('inf') else None
        isoform_hit.diff_to_gene_TTS = nearest_end_diff if nearest_end_diff!=float('inf') else None
    else:
        isoform_hit.diff_to_gene_TSS = nearest_end_diff if nearest_start_diff!=float('inf') else None
        isoform_hit.diff_to_gene_TTS = nearest_start_diff if nearest_end_diff!=float('inf') else None


def categorize_incomplete_matches(trec, ref):
    """
    intron_retention --- at least one trec exon covers at least two adjacent ref exons
    complete --- all junctions agree and is not IR
    5prime_fragment --- all junctions agree but trec has less 5' exons. The isoform is a 5' fragment of the reference transcript
    3prime_fragment --- all junctions agree but trec has less 3' exons. The isoform is a 3' fragment of the reference transcript
    internal_fragment --- all junctions agree but trec has less 5' and 3' exons
    """
    # check intron retention
    ref_exon_tree = IntervalTree()
    for i,e in enumerate(ref.exons): ref_exon_tree.insert(e.start, e.end, i)
    for e in trec.exons:
        if len(ref_exon_tree.find(e.start, e.end)) > 1: # multiple ref exons covered
            return "intron_retention"

    agree_front = trec.junctions[0]==ref.junctions[0]
    agree_end   = trec.junctions[-1]==ref.junctions[-1]
    if agree_front:
        if agree_end:
            return "complete"
        else: # front agrees, end does not
            return ("5prime_fragment" if trec.strand=='+' else '3prime_fragment')
    else:
        if agree_end: # front does not agree, end agrees
            return ("3prime_fragment" if trec.strand=='+' else '5prime_fragment')
        else: # TODO: check if the case of the test would be possible
            return "internal_fragment"

def categorize_full_matches(diff_tss, diff_tts):
    # subcategory for matching 5' and matching 3'
    if abs(diff_tss) <= 50 and abs(diff_tts) <= 50:
            subtype = 'reference_match'
    # subcategory for matching 5' and non-matching 3'
    if abs(diff_tss) <= 50 and abs(diff_tts) > 50:
        subtype = 'alternative_3end'
    # subcategory for matching 3' and non-matching 5'
    if abs(diff_tss) > 50 and abs(diff_tts) <= 50:
        subtype = 'alternative_5end'
    # subcategory for non-matching 3' and non-matching 5'
    if abs(diff_tss) > 50 and abs(diff_tts) > 50:
        subtype = 'alternative_3end5end'
    return subtype


def add_coding_info(isoform_hit, cds_info):
    isoform_hit.update({
        "coding": "coding",
        "CDS_length": cds_info.cds_length,
        "CDS_start": cds_info.cds_start,
        "CDS_end": cds_info.cds_end,
        "CDS_type": cds_info.cds_type,
        "protein_length": cds_info.protein_length,
        "psauron_score": cds_info.psauron_score
    })