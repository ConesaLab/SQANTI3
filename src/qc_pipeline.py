import io
import os, timeit, sys
import shutil
import subprocess

from collections.abc import Iterator
from csv import DictWriter
from multiprocessing import Pool, get_start_method

from src.utilities.indels_annot import calc_indels_from_sam

from src.qc_output import (
    cleanup, generate_report, generate_tusco_report, save_isoforms_info,
    write_classification_output, write_isoform_hits, write_junction_output, write_junction_parquet,
    write_omitted_isoforms, write_collapsed_GFF_with_CDS, IsoformOutputInfo,
    read_spilled_isoforms, read_spilled_summary
)
from src.helpers import (
    get_corr_filenames, get_class_junc_filenames, get_spill_dir, rename_novel_genes,
    novel_gene_name,
    sequence_correction, needs_corrected_fasta, needs_corrected_gtf, predictORF, get_corr_bam_name,
    sort_and_index_alignment
    )
from src.parsers import (
    get_fusion_component, reference_by_chromosome, read_genome
)
from src.config import FIELDS_CLASS 
from src.commands import (
    ISOANNOT_PROG, GTF_to_genePred, get_genepred_name
)
from src.qc_computations import (
    add_fsm_gene_stats, add_gene_expression, apply_full_length_counts, assign_expression,
    fsm_gene_classes, new_fsm_gene_stats, process_rts_by_chromosome, read_full_length_counts,
    read_isoform_expression
)
from src.classification_preprocessing import (
    initialize_isoform_hits, read_CAGE_peaks, read_polyA_peaks,
    read_polyA_motifs, read_phyloP_bed, SJ_coverage, TSS_ratio_calculation
)
from src.classification_main import isoform_classification_pipeline
from src.module_logging import qc_logger

def run(args, genome_dict=None, reference=None):
    global isoform_hits_name

    # Get filenames
    corrGTF, corrSAM, corrFASTA, corrORF , corrCDS_GTF_GFF = get_corr_filenames(args.dir, args.output) # Fix the path to the corrected CDS file
    corrBAM = get_corr_bam_name(args.dir, args.output)
    badstrandGTF = args.dir + "/unknown_strand.gtf"
    outputClassPath, outputJuncPath = get_class_junc_filenames(args.dir,args.output)

    start3 = timeit.default_timer()

    # The corrected GTF is only made when it is kept or the TSS ratio reads it
    write_gtf = (needs_corrected_gtf(args) or args.short_reads is not None
                 or args.SR_bam is not None)

    qc_logger.info("Parsing provided files")
    # With chunks, the genome and the parsed reference can come from the
    # parent process, which read them once for all the chunks
    if genome_dict is None:
        genome_dict = read_genome(args.refFasta, args.dir)
    ## correction of sequences and ORF prediction (if gtf provided instead of fasta file, correction of sequences will be skipped)
    sequence_correction(args.dir, args.output, args.cpus, args.chunks, args.fasta,
                        genome_dict, badstrandGTF, args.refFasta, args.isoforms, args.aligner_choice,
                        gmap_index=args.gmap_index, annotation=args.refGTF,
                        strand_source=args.strand_source, aligned=args.aligned,
                        minimap2_preset=args.minimap2_preset, minimap2_args=args.minimap2_args,
                        minimap2_index=args.minimap2_index,
                        write_fasta=needs_corrected_fasta(args),
                        alignment_outputs=args.alignment_outputs,
                        alignment_summary=getattr(args, 'alignment_summary', False),
                        write_gtf=write_gtf)
    
    cdsDict = predictORF(args.dir, args.include_ORF, args.orf_input, 
                         corrFASTA, corrORF,args.psauron_threshold, args.cpus)

    ## parse reference id (GTF), handed out one chromosome at a time
    if reference is None:
        reference = reference_by_chromosome(args.refGTF,args.dir,args.output, list(genome_dict.keys()),
                                            args.genename, args.isoAnnotLite)

    ## parse query isoforms: the classification reads them one chromosome at a time
    qc_logger.info("**** Parsing Isoforms.")
    # Without the GTF, sequence_correction wrote the genePred of the alignments
    corrgenPred = GTF_to_genePred(corrGTF) if os.path.exists(corrGTF) else get_genepred_name(corrGTF)

    ## Run indel computation if the alignment exists: the SAM of this run, or the sorted BAM
    ## that a previous run left when its corrected FASTA is reused
    # indelsJunc: dict of pbid --> list of junctions near indel (in Interval format)
    # indelsTotal: dict of pbid --> total indels count
    if os.path.exists(corrSAM):
        (indelsJunc, indelsTotal) = calc_indels_from_sam(corrSAM, write_table=args.alignment_outputs)
        # Without alignment outputs no BAM is written, and nothing else reads the SAM
        if not args.alignment_outputs:
            os.remove(corrSAM)
    elif os.path.exists(corrBAM):
        (indelsJunc, indelsTotal) = calc_indels_from_sam(corrBAM, write_table=args.alignment_outputs)
    else:
        indelsJunc = None
        indelsTotal = None

    # Preprocess isoform data
    fusion_components =  get_fusion_component(args.isoforms) if args.is_fusion else {}
    isoform_hits_name = initialize_isoform_hits(args.dir, args.output,args.isoform_hits)
    star_out, star_index, SJcovNames,\
        SJcovInfo, fields_junc_cur = SJ_coverage(args.short_reads, args.coverage,
                                                 args.refFasta, args.dir, args.cpus)
    ratio_TSS_dict = TSS_ratio_calculation(args.SR_bam, args.short_reads, star_out,
                                           star_index, corrGTF, args.ratio_TSS_metric, args.dir,
                                           args.cpus, args.bam_index_dir)
    # Nothing else reads the corrected GTF when it is not kept (SQANTI-reads): remove it now,
    # as it is as large as the SAM on millions of reads, instead of after the classification
    if not needs_corrected_gtf(args) and os.path.exists(corrGTF):
        os.remove(corrGTF)
    cage_peak_obj = read_CAGE_peaks(args.CAGE_peak)
    polya_peak_obj = read_polyA_peaks(args.polyA_peak)
    polyA_motif_list = read_polyA_motifs(args.polyA_motif_list)
    phyloP_reader = read_phyloP_bed(args.phyloP_bed)

    # isoform classification + intra-priming + id and junction characterization, one
    # chromosome at a time; the TSS ratio, indels and junction data of each isoform are added
    # there too, as each chromosome is written to spill_dir
    spill_dir = get_spill_dir(args.dir, args.output)
    spilled = isoform_classification_pipeline(
        args.sites, args.window, args.is_fusion,
        corrgenPred, reference, genome_dict, indelsJunc, indelsTotal, cdsDict,
        outputJuncPath, fusion_components, isoform_hits_name,
        SJcovNames, SJcovInfo, fields_junc_cur, ratio_TSS_dict, cage_peak_obj,
        polya_peak_obj, polyA_motif_list, phyloP_reader, spill_dir,
        write_junctions=not args.classification_only)
    # The genePred written from the alignments (SQANTI-reads) is read by the classification
    # only: remove it now, not with the other intermediate files once the run ends
    if not write_gtf:
        os.remove(corrgenPred)


    qc_logger.info(f"Number of classified isoforms: {spilled['n_isoforms']}")

    # The steps that need all the isoforms are avoided in the parallel implementation
    # They are run instead after combining the chunks
    if args.chunks != 1:
        qc_logger.info("Writing output files")
        save_isoforms_info(spilled, fields_junc_cur, args.dir, args.output)

    else:
        # Per-gene data (novel genes, FSM class, expression), FL counts and RT switching,
        # then the classification and the other outputs
        finalize_isoforms(args, [spilled['groups']], spilled['n_isoforms'], spilled['junction_ranges'],
                          fields_junc_cur, genome_dict, corrGTF, corrFASTA, corrCDS_GTF_GFF,
                          outputClassPath, outputJuncPath)
        shutil.rmtree(spill_dir, ignore_errors=True)

        # The alignments are kept as a sorted, indexed BAM (with chunks, after combining them)
        if os.path.exists(corrSAM):
            sort_and_index_alignment(corrSAM, corrBAM, args.cpus)

        ## Generating report
        if args.report != 'skip':
            # Main SQANTI3 report
            generate_report(args.saturation, args.report, outputClassPath, outputJuncPath, args.cpus)
         # Run TUSCO benchmarking report if requested

        if hasattr(args, 'tusco') and args.tusco:
            # Pass both sample GTF (corrected) and reference GTF for IGV-like plots
            generate_tusco_report(args.tusco, outputClassPath, corrGTF, args.refGTF)
        cleanup(outputClassPath, outputJuncPath)

    stop3 = timeit.default_timer()
    qc_logger.info(f"SQANTI3 complete in {round(stop3 - start3,2)} sec.")


# What _classification_group reads besides its arguments: set by finalize_isoforms before the
# workers are forked, so they share it instead of receiving it with every group
_CLASSIFICATION_STATE = {}


def _classification_group(path: str, first_novel_index: int, header: list[str] | None
                          ) -> tuple[str, list[str] | None, dict, dict, int]:
    """
    Final values and classification rows of the isoforms of one group.

    Loads the isoforms written by spill_isoforms (and removes the file, which nothing reads
    again), gives each its novel gene, FSM class, RT switching, FL counts and expression, and
    formats the rows of the classification with header as its columns.

    :param path: file of the group written by spill_isoforms
    :param first_novel_index: number of the first novel gene of the group
    :param header: columns of the classification, or None to take the keys of the first
                   isoform of the group
    :return: (rows as tab-separated text, header used or None for a group without isoforms,
             omitted isoforms (--min_ref_len), output info of every isoform when the CDS GFF or
             the isoform hits are written, isoforms missing from the FL count file)
    """
    state = _CLASSIFICATION_STATE
    isoforms_info = rename_novel_genes(read_spilled_isoforms(path), state['novel_gene_prefix'],
                                       first_novel_index)
    os.remove(path)
    for iso, hit in isoforms_info.items():
        hit.FSM_class = state['gene_class_map'][hit.geneName()]
        if state['RTS_info'] is not None:
            hit.RTS_stage = "TRUE" if iso in state['RTS_info'] else "FALSE"
    n_missing_fl = 0
    if state['fl_counts'] is not None:
        n_missing_fl = apply_full_length_counts(state['fl_counts'], isoforms_info)
    assign_expression(isoforms_info, state['exp_dict'], state['gene_exp_dict'])

    if header is None and isoforms_info:
        header = list(next(iter(isoforms_info.values())).as_dict().keys())
    rows = io.StringIO()
    omitted = {}
    output_info = {}
    if isoforms_info:
        fout_class = DictWriter(rows, fieldnames=header, delimiter='\t')
        for iso, hit in isoforms_info.items():
            # Isoforms omitted by --min_ref_len are left out of the classification
            if (state['omit_short'] and hit.ref_length is not None
                    and int(hit.ref_length) <= state['min_ref_len']):
                omitted[iso] = hit
            else:
                fout_class.writerow(hit.as_dict())
            # Kept for the files written after the classification (the isoform hits
            # include the omitted isoforms)
            if state['keep_output_info']:
                output_info[iso] = IsoformOutputInfo(hit, state['isoform_hits'])
    result = (rows.getvalue(), header, omitted, output_info, n_missing_fl)

    return result


def _classification_group_task(task: tuple[str, int, list[str] | None]) -> tuple:
    """_classification_group on a tuple of its arguments, for Pool.imap."""
    result = _classification_group(*task)

    return result


def _classified_groups(groups: list[str], first_novel_indexes: list[int],
                       n_workers: int) -> Iterator[tuple]:
    """
    Results of _classification_group for every group, in the order of groups.

    The groups up to the first one with isoforms are done here, as it gives the header of the
    classification; the rest, with that header, in up to n_workers forked processes when the
    start method is fork (imap keeps the order and holds only the results that arrive early).

    :param groups: files of the groups, in output order
    :param first_novel_indexes: number of the first novel gene of each group
    :param n_workers: number of processes for the groups after the first one with isoforms
    :return: generator of the tuples returned by _classification_group
    """
    header = None
    n_done = 0
    while header is None and n_done < len(groups):
        group_result = _classification_group(groups[n_done], first_novel_indexes[n_done], None)
        header = group_result[1]
        n_done += 1
        yield group_result
    tasks = [(groups[i], first_novel_indexes[i], header) for i in range(n_done, len(groups))]
    if n_workers > 1 and len(tasks) > 1 and get_start_method() == 'fork':
        with Pool(min(n_workers, len(tasks))) as pool:
            yield from pool.imap(_classification_group_task, tasks)
    else:
        for task in tasks:
            yield _classification_group(*task)


def finalize_isoforms(args, group_lists, n_isoforms, junction_ranges, fields_junc_cur, genome_dict,
                      corrGTF, corrFASTA, corrCDS_GTF_GFF, outputClassPath, outputJuncPath,
                      junction_files=None):
    """
    Add what depends on all the isoforms and write the outputs, reading the classified
    isoforms one chromosome at a time (in output order: chunk by chunk, then by chromosome
    and id). A first pass over the isoform summaries makes the per-gene data in that order
    (novel gene numbers, FSM classes, gene expression sums); the second pass gives each
    isoform its novel gene, FSM class, RT switching, FL counts and expression and writes it to
    the classification. Then the GFF with CDS, the junctions, the omitted isoforms and the
    isoform hits are written. Only the per-isoform data needed by these last files is kept.

    :param args: QC arguments
    :param group_lists: for each chunk (one without chunks), the files of classified isoforms
                        in output order (isoform_classification_pipeline)
    :param n_isoforms: number of classified isoforms
    :param junction_ranges: chromosome -> byte ranges of its rows in the junction table, or
                            None to find them in the table
    :param fields_junc_cur: header of the junction table
    :param genome_dict: genome already read, or None to read it
    :param junction_files: junction tables written during the classification, read in order
                           as one table (one per chunk), or None for the _tmp table of
                           outputJuncPath. They are removed once the junctions are written.
    """
    groups = [path for paths in group_lists for path in paths]

    # First pass: per-gene data, in output order as when all the isoforms were in one dict
    exp_dict = read_isoform_expression(args.expression, args.short_reads, args.dir, corrFASTA, args.cpus)
    gene_exp_dict = {} if exp_dict is not None else None
    gene_stats = new_fsm_gene_stats()
    novel_gene_index = 1
    # Number of the first novel gene of each group, for the second pass
    first_novel_indexes = []
    for path in groups:
        first_novel_indexes.append(novel_gene_index)
        for iso, gene, structural_category in read_spilled_summary(path):
            if gene is None:
                gene = novel_gene_name(novel_gene_index, args.novel_gene_prefix)
                novel_gene_index += 1
            add_fsm_gene_stats(gene_stats, gene, structural_category)
            if gene_exp_dict is not None:
                add_gene_expression(exp_dict, gene_exp_dict, iso, gene)
    gene_class_map = fsm_gene_classes(gene_stats)
    qc_logger.info(f"After classify fsm: {n_isoforms}")

    ## FL count file
    fl_counts = None
    if args.fl_count:
        fl_counts = read_full_length_counts(args.fl_count, args.counts_design, args.min_expression)
    else:
        qc_logger.info("Full-length read abundance files not provided.")

    ## RT-switching computation (it needs the junction table; RTS_stage is NA without it)
    RTS_info = None
    if not args.classification_only:
        qc_logger.info("RT-switching computation")
        RTS_info = process_rts_by_chromosome(outputJuncPath, args.refFasta, genome_dict, junction_ranges,
                                             junction_files=junction_files,
                                             n_workers=args.cpus)
        qc_logger.info(f"After RTS classification: {n_isoforms}")

    #### qc_logger.infoing output file:
    qc_logger.info("Writing output files")
    omit_short = args.min_ref_len > 0 and not args.is_fusion
    omitted = {}
    output_info = {}
    n_missing_fl = 0
    # The groups are loaded, completed and formatted in parallel (most of the time of this
    # step for millions of reads); each group file is removed once loaded, so the disk does
    # not hold it while the classification and the junctions are written
    _CLASSIFICATION_STATE.update(
        novel_gene_prefix=args.novel_gene_prefix, gene_class_map=gene_class_map,
        RTS_info=RTS_info, fl_counts=fl_counts, exp_dict=exp_dict, gene_exp_dict=gene_exp_dict,
        omit_short=omit_short, min_ref_len=int(args.min_ref_len),
        keep_output_info=bool(args.include_ORF or args.isoform_hits),
        isoform_hits=args.isoform_hits)
    with open(outputClassPath, 'w') as h:
        fout_class = None
        for rows, header, group_omitted, group_info, group_missing in _classified_groups(
                groups, first_novel_indexes, args.cpus):
            # Write final classification, with the header of the first isoform
            if fout_class is None and header is not None:
                fout_class = DictWriter(h, fieldnames=header, delimiter='\t')
                fout_class.writeheader()
            h.write(rows)
            omitted.update(group_omitted)
            output_info.update(group_info)
            n_missing_fl += group_missing
    _CLASSIFICATION_STATE.clear()
    if fout_class is None:
        # No isoform: fails as writing the classification of no isoform always did
        write_classification_output({}, outputClassPath)
    if n_missing_fl > 0:
        qc_logger.warning(f"{n_missing_fl} isoforms not found in FL count file. Assigned counts as 0.")

    # Write corrected GTF with CDS
    if args.include_ORF:
        write_collapsed_GFF_with_CDS(output_info, corrGTF, corrCDS_GTF_GFF)

    # Now that RTS info is obtained, we can write the final junctions.txt. With --parquet and
    # no later step that reads the text (report, IsoAnnot Lite), they are written in Parquet
    # straight away
    if not args.classification_only:
        if (getattr(args, 'parquet', False) and getattr(args, 'report', 'html') == 'skip'
                and not getattr(args, 'isoAnnotLite', False)):
            write_junction_parquet(os.path.splitext(outputJuncPath)[0] + ".parquet", RTS_info,
                                   fields_junc_cur, junction_files, remove_tables=True)
        else:
            write_junction_output(outputJuncPath, RTS_info, fields_junc_cur, junction_files,
                                  remove_tables=True)

    #write omitted isoforms if requested minimum reference length is more than 0,
    #with the classification header even when no isoform is omitted
    if omit_short:
        write_omitted_isoforms(omitted, args.dir, args.output, args.min_ref_len, args.is_fusion,
                               header=None if fout_class is None else fout_class.fieldnames)

    #isoform hits to file if requested
    if args.isoform_hits:
        write_isoform_hits(args.dir, args.output, output_info)


### IsoAnnot Lite implementation
# ISOANNOT_PROG =  os.path.join(utilitiesPath, "IsoAnnotLite_SQ3.py")

# TODO: Change this so it is part of SQANTI, called as a function and not as a external script
def run_isoAnnotLite(correctedGTF, outClassFile, outJuncFile, outName, gff3_opt):
    if gff3_opt:
        iso_out = os.path.join(os.path.dirname(correctedGTF), outName)
        isoAnnot_sum = iso_out + ".isoAnnotLite_stats.txt"
        ISOANNOT_CMD = f"python3 {ISOANNOT_PROG} {correctedGTF} {outClassFile} {outJuncFile} -gff3 {gff3_opt} -o {iso_out} -novel -stdout {isoAnnot_sum}"
    else:
        iso_out = os.path.join(os.path.dirname(correctedGTF), outName)
        ISOANNOT_CMD = f"python3 {ISOANNOT_PROG} {correctedGTF} {outClassFile} {outJuncFile} -o {iso_out} -novel"
    if subprocess.check_call(ISOANNOT_CMD, shell=True)!=0:
        qc_logger.error(f"Command failed: {ISOANNOT_CMD}")
        sys.exit(1)
