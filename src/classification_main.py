import io
import os
from collections import Counter, defaultdict
from csv import DictReader

from src.classification_steps import (
    assign_genomic_coordinates, classify_isoform,
    detect_nmd, fill_cds_info, find_polya_motif_info,
    process_cage_peak_info, process_polya_peak_info
) # type: ignore
from src.parsers import genepred_chromosome_offsets, isoforms_of_chromosome
from src.qc_computations import isoforms_junctions, ratio_TSS_dict_reading
from src.qc_output import JunctionRows, JunctionWriter, spill_isoforms, write_junction_info
from src.utils import alphanum_key
from src.module_logging import qc_logger

# TODO: Check why there is a temporary classification output
def isoform_classification_pipeline(
        sites,window,is_fusion, corrgenPred, reference, genome_dict, indelsJunc, indelsTotal, cdsDict,
        outputJuncPath, fusion_components,isoform_hits_name,SJcovNames,
        SJcovInfo, fields_junc_cur,ratio_TSS_dict, cage_peak_obj, polya_peak_obj,
        polyA_motif_list, phyloP_reader, spill_dir, write_junctions=True
        ):
    """
    Classify the query isoforms one chromosome at a time: only the queries and the reference
    of the chromosome being classified are in memory. The isoforms of each chromosome get
    their per-isoform data (TSS ratio, indels, junction summary) and are written to a file
    in spill_dir, sorted as the whole output is sorted (by chromosome, then id, in natural
    order); the per-gene data is added when the outputs are written (qc_pipeline).

    :param corrgenPred: genePred of the corrected query isoforms
    :param reference: CachedReference or InMemoryReference (parsers.reference_by_chromosome)
    :param indelsTotal: dict of isoform -> number of indels, or None without alignment
    :param spill_dir: folder for the files of classified isoforms
    :param write_junctions: write the junction table; if False (--classification_only), the
                            junctions of each isoform are only summarised into its columns
    :return: dict with 'groups' (files of classified isoforms, in output order),
             'junction_ranges' (chromosome -> byte ranges of its rows in the junction table)
             and 'n_isoforms'
    """
    # running classification
    qc_logger.info("**** Performing Classification of Isoforms")

    accepted_canonical_sites = list(sites.split(","))
    # Creates a temporary file to write the junction results
    handle_junc = None
    if write_junctions:
        handle_junc = open(outputJuncPath+"_tmp", "w")
        fout_junc = JunctionWriter(handle_junc, fieldnames=fields_junc_cur, delimiter='\t')
        fout_junc.writeheader()
    if ratio_TSS_dict is not None:
        qc_logger.info('**** Adding TSS ratio data.')

    offsets_by_chr = genepred_chromosome_offsets(corrgenPred)
    # Chromosomes whose names sort as equal (alphanum_key) form one group, written together:
    # sorting all the isoforms by chromosome and id would interleave their isoforms
    group_of = {chrom: tuple(alphanum_key(chrom)) for chrom in offsets_by_chr}
    left_in_group = Counter(group_of.values())
    classified = defaultdict(dict)
    junction_ranges = {}
    spilled = {}
    n_isoforms = 0
    os.makedirs(spill_dir, exist_ok=True)
    for chrom in list(offsets_by_chr):
        records = isoforms_of_chromosome(corrgenPred, offsets_by_chr.pop(chrom))
        refs_1exon_by_chr, refs_exons_by_chr, junctions_by_chr, \
            junctions_by_gene, start_ends_by_gene = reference.load(chrom)
        group = group_of[chrom]
        junctions_start = handle_junc.tell() if write_junctions else 0
        # Values of each junction of the chromosome that do not depend on the query
        site_cache = {}
        for rec in records:
            # Find best reference hit
            isoform_hit = classify_isoform(rec, refs_1exon_by_chr, refs_exons_by_chr, junctions_by_chr,
                                            junctions_by_gene, start_ends_by_gene, genome_dict, isoform_hits_name,window)
            # write out junction information (or, without a junction table, summarise it now:
            # the same rows give the same junction columns)
            if not write_junctions:
                fout_junc = JunctionRows()
            write_junction_info(rec, junctions_by_chr, accepted_canonical_sites, indelsJunc,
                                genome_dict, fout_junc, SJcovInfo, SJcovNames, phyloP_reader,
                                site_cache)
            if not write_junctions:
                isoforms_junctions({rec.id: isoform_hit}, fout_junc)

            # look at Cage Peak info (if available)
            if cage_peak_obj is not None:
                process_cage_peak_info(isoform_hit, rec, cage_peak_obj)

            # look at PolyA Peak info (if available)
            if polya_peak_obj is not None:
                process_polya_peak_info(isoform_hit, rec, polya_peak_obj)

            # polyA motif finding: look within 50 bp upstream of 3' end for the highest ranking polyA motif signal (user provided)
            if polyA_motif_list is not None:
                find_polya_motif_info(isoform_hit, rec, genome_dict, polyA_motif_list)

            # Fill in ORF/coding info and NMD detection
            fill_cds_info(isoform_hit, rec, cdsDict, is_fusion, fusion_components)

            # Assign the genomic coordinates of the CDS start and end
            if isoform_hit.coding == "coding":
                assign_genomic_coordinates(isoform_hit, rec)

            if isoform_hit.CDS_genomic_end is not None:
                detect_nmd(isoform_hit, rec)
            classified[group][rec.id] = isoform_hit

        # tell() flushes the rows of this chromosome, so they can be read back
        junctions_end = handle_junc.tell() if write_junctions else 0
        if junctions_end > junctions_start:
            junction_ranges[chrom] = [(junctions_start, junctions_end)]
        left_in_group[group] -= 1
        if left_in_group[group] == 0:
            isoforms = finish_isoform_group(classified.pop(group), outputJuncPath+"_tmp",
                                            [junction_ranges[c] for c in group_of
                                             if group_of[c] == group and c in junction_ranges],
                                            fields_junc_cur, ratio_TSS_dict, indelsTotal)
            spilled[group] = os.path.join(spill_dir, f"{len(spilled)}.pkl")
            spill_isoforms(isoforms, spilled[group])
            n_isoforms += len(isoforms)
    if write_junctions:
        handle_junc.close()

    result = {'groups': [spilled[group] for group in sorted(spilled)],
              'junction_ranges': junction_ranges, 'n_isoforms': n_isoforms}

    return result


def finish_isoform_group(isoforms, junctions_file, ranges, fields_junc, ratio_TSS_dict, indelsTotal):
    """
    Sort the isoforms of a group of chromosomes as the output is sorted and add the data that
    depends only on each isoform: TSS ratio, number of indels and the junction summary.

    :param isoforms: dict of isoform -> myQueryTranscripts, in classification order
    :param junctions_file: junction table written during the classification
    :param ranges: byte ranges of the rows of each chromosome of the group in that table
    :param fields_junc: header of the junction table
    :param ratio_TSS_dict: TSS ratios, or None
    :param indelsTotal: isoform -> number of indels, or None
    :return: dict of isoform -> myQueryTranscripts, sorted by id in natural order (stable)
    """
    # Sort isoforms by id; all the chromosomes of the group sort as equal.
    # Take into account that the ID is a string with numbers
    iso_keys = sorted(isoforms.keys(), key=lambda x: alphanum_key(isoforms[x].isoform))
    isoforms = {key: isoforms[key] for key in iso_keys}

    if ratio_TSS_dict is not None:
        isoforms = ratio_TSS_dict_reading(isoforms, ratio_TSS_dict, announce=False)

    if indelsTotal is not None:
        for iso in isoforms:
            if iso in indelsTotal:
                isoforms[iso].n_indels = indelsTotal[iso]
            else:
                isoforms[iso].n_indels = 0

    ## Read junction files and create attributes per id (without a junction table, the
    ## classification summarised the junctions of each isoform)
    result = isoforms
    if ranges:
        rows = junction_rows(junctions_file, ranges)
        result = isoforms_junctions(isoforms, DictReader(rows, fieldnames=fields_junc, delimiter='\t'))

    return result


def junction_rows(junctions_file, ranges):
    """
    Yield the lines of the junction table in the given byte ranges, one range in memory at a time
    (the whole group as one string took about five times its size in the file).

    :param junctions_file: junction table written during the classification
    :param ranges: byte ranges of the rows of each chromosome, as in finish_isoform_group
    :return: iterator of lines with universal newlines, as the table was read with open() before
    """
    with open(junctions_file, 'rb') as handle:
        for chrom_ranges in ranges:
            for start, end in chrom_ranges:
                handle.seek(start)
                piece = io.BytesIO(handle.read(end - start))
                yield from io.TextIOWrapper(piece, encoding='utf-8', newline=None)
