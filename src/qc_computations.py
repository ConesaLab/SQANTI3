import os
import shutil
from collections import defaultdict
from csv import DictWriter
from multiprocessing import Pool, get_start_method

from src.utilities.rt_switching import FIELDS_RTS, rts
from src.parsers import expression_parser, parse_counts, read_counts_design, read_genome
from src.utilities.short_reads import kallisto
from src.utils import pstdev, is_expressed
from src.module_logging import qc_logger

def process_rts(isoforms_info, outputJuncPath, genome, genome_dict=None,extension="_tmp"):
    """
    RTS_info: dict of (pbid) -> list of RT junction. if RTS_info[pbid] == [], means all junctions are non-RT.
    """
    if genome_dict is None:
        genome_dict = read_genome(genome, os.path.dirname(outputJuncPath) or '.')

    RTS_info = rts([outputJuncPath+extension, genome, "-a"], genome_dict)
    for pbid in isoforms_info:
        if pbid in RTS_info:
            isoforms_info[pbid].RTS_stage = "TRUE"
        else:
            isoforms_info[pbid].RTS_stage = "FALSE"

    return isoforms_info, RTS_info


def junction_ranges_by_chromosome(junctions_file: str) -> dict[str, list[tuple[int, int]]]:
    """
    Byte ranges of the runs of consecutive rows of each chromosome in a junction file.

    :param junctions_file: junction table with a header line and a 'chrom' column
    :return: chromosome -> list of (start, end) byte offsets, in file order; chromosomes in
             order of first appearance
    """
    result = {}
    with open(junctions_file, 'rb') as handle:
        chrom_col = handle.readline().rstrip(b'\r\n').split(b'\t').index(b'chrom')
        position = handle.tell()
        previous = None
        for line in handle:
            # Empty lines are skipped, as csv.DictReader does
            if line.strip():
                chrom = line.split(b'\t', chrom_col + 1)[chrom_col].decode()
                if chrom == previous:
                    result[chrom][-1] = (result[chrom][-1][0], position + len(line))
                else:
                    result.setdefault(chrom, []).append((position, position + len(line)))
                    previous = chrom
            position += len(line)

    return result


# What _rts_of_chromosome reads besides its arguments: set by process_rts_by_chromosome before
# the workers are forked, so they share the genome instead of receiving it with every chromosome
_RTS_STATE = {}


def _rts_of_chromosome(task: tuple[str, list[tuple[int, int, int]]]) -> tuple[dict, list]:
    """
    RT-switching of the junctions of one chromosome, in a folder of its own.

    Copies the rows of the chromosome to a block table in work_dir, runs rts() on it (which
    writes its results in work_dir/RTS) and removes work_dir.

    :param task: (work_dir, ranges): a folder that does not exist yet, and the rows of the
                 chromosome as (table, start, end) byte ranges of the junction tables
    :return: (RTS_info of the chromosome, its result rows as (where the junction is first
             found as (table, byte offset), row), in the order rts() wrote them)
    """
    work_dir, ranges = task
    state = _RTS_STATE
    junction_cols = state['junction_cols']
    os.makedirs(work_dir, exist_ok=True)
    block_file = os.path.join(work_dir, "rts_block")
    # Where each junction is first found, as (table, byte offset): the row under which
    # rts() reports it
    first_row = {}
    sources = [open(path, 'rb') for path in state['junction_files']]
    try:
        with open(block_file, 'wb') as block:
            block.write(state['header'])
            for i, start, end in ranges:
                sources[i].seek(start)
                rows = sources[i].read(end - start)
                block.write(rows)
                if not state['in_order']:
                    position = start
                    for row in rows.splitlines(keepends=True):
                        fields = row.rstrip(b'\r\n').split(b'\t')
                        key = (fields[junction_cols[0]], fields[junction_cols[1]],
                               int(fields[junction_cols[2]]), int(fields[junction_cols[3]]))
                        first_row.setdefault(key, (i, position))
                        position += len(row)
    finally:
        for source in sources:
            source.close()
    rts_info = rts([block_file, state['genome'], "-a"], state['genome_dict'])
    rts_rows = []
    with open(os.path.join(work_dir, "RTS", "sj.rts.results.tsv"), 'rb') as results:
        results.readline()
        for row in results:
            fields = row.split(b'\t')
            key = (None if state['in_order']
                   else (fields[2], fields[3], int(fields[4]), int(fields[5])))
            rts_rows.append((first_row.get(key, (0, 0)), row))
    shutil.rmtree(work_dir)
    result = (rts_info, rts_rows)

    return result


def process_rts_by_chromosome(outputJuncPath: str, genome: str, genome_dict=None, junction_ranges=None,
                              extension: str = "_tmp", junction_files=None,
                              n_workers: int = 1) -> dict[str, list[str]]:
    """
    RT-switching of every junction, as process_rts finds it, one chromosome at a time: only the
    junctions of one chromosome are in memory. A junction is the same only on its chromosome,
    so each chromosome gives the same calls as the whole file, and RTS/sj.rts.results.tsv gets
    the same rows in the same order (rows sorted back to file order when the rows of a
    chromosome are not together, as after combining chunks).

    :param outputJuncPath: junction file path, without the extension of the table to read
    :param genome: reference genome FASTA
    :param genome_dict: genome already read, or None to read it
    :param junction_ranges: chromosome -> byte ranges of its rows in the table (as made by
                            junction_ranges_by_chromosome), or None to find them; only
                            for a single table
    :param extension: extension of the junction table to read
    :param junction_files: junction tables read as one table, in order (the tables of the
                           chunks, with the same header), or None for outputJuncPath +
                           extension
    :param n_workers: number of chromosomes done at the same time, in forked processes (one
                      when the start method is not fork)
    :return: RTS_info, dict of isoform -> list of its RT-switching junction numbers
    """
    if genome_dict is None:
        genome_dict = read_genome(genome, os.path.dirname(outputJuncPath) or '.')
    if junction_files is None:
        junction_files = [outputJuncPath + extension]
    if junction_ranges is None or len(junction_files) > 1:
        file_ranges = [junction_ranges_by_chromosome(path) for path in junction_files]
    else:
        file_ranges = [junction_ranges]
    # Ranges of each chromosome as (table, start, end), in the order of the tables read one
    # after the other; chromosomes in order of first appearance
    chrom_ranges = {}
    for i, ranges in enumerate(file_ranges):
        for chrom, chrom_runs in ranges.items():
            chrom_ranges.setdefault(chrom, []).extend((i, start, end) for start, end in chrom_runs)
    # Rows come back in file order when every chromosome is one run of rows
    in_order = all(len(ranges) == 1 for ranges in chrom_ranges.values())
    results_file = os.path.join(os.path.dirname(os.path.abspath(outputJuncPath)), "RTS",
                                "sj.rts.results.tsv")
    RTS_info = {}
    rts_rows = []
    with open(junction_files[0], 'rb') as source:
        header = source.readline()
    columns = header.rstrip(b'\r\n').split(b'\t')
    _RTS_STATE.update(
        junction_files=junction_files, header=header, in_order=in_order, genome=genome,
        genome_dict=genome_dict,
        junction_cols=[columns.index(name) for name in
                       (b'chrom', b'strand', b'genomic_start_coord', b'genomic_end_coord')])
    # Each chromosome in a folder of its own, so they can run at the same time; the results
    # are taken in chromosome order, as when they ran one after the other
    tasks = [(f"{outputJuncPath}_rts_{k}", ranges)
             for k, ranges in enumerate(chrom_ranges.values())]
    if n_workers > 1 and len(tasks) > 1 and get_start_method() == 'fork':
        with Pool(min(n_workers, len(tasks))) as pool:
            chromosome_results = list(pool.imap(_rts_of_chromosome, tasks))
    else:
        chromosome_results = [_rts_of_chromosome(task) for task in tasks]
    _RTS_STATE.clear()
    for chrom_info, chrom_rows in chromosome_results:
        RTS_info.update(chrom_info)
        # Arrival number of each row over all the chromosomes, taken before the list grows
        n_before = len(rts_rows)
        rts_rows.extend((first, n_before + k, row) for k, (first, row) in enumerate(chrom_rows))
    # The rows of one junction keep their order, so sorting by first row and arrival restores
    # the order of the whole-file run
    rts_rows.sort(key=lambda item: item[:2])
    # Without junctions rts() never ran, but the results file is written with its header
    os.makedirs(os.path.dirname(results_file), exist_ok=True)
    with open(results_file, 'w') as handle:
        DictWriter(handle, fieldnames=FIELDS_RTS, delimiter='\t').writeheader()
    with open(results_file, 'ab') as handle:
        handle.writelines(row for _, _, row in rts_rows)

    return RTS_info


def new_fsm_gene_stats() -> defaultdict:
    """Empty per-gene isoform counts for the FSM classes (count and whether it has an FSM)."""
    result = defaultdict(lambda: {"count": 0, "has_FSM": False})

    return result


def add_fsm_gene_stats(gene_stats: defaultdict, gene: str, structural_category: str) -> None:
    """
    Count one isoform in the per-gene counts for the FSM classes.

    :param gene_stats: counts made by new_fsm_gene_stats
    :param gene: gene name of the isoform (geneName())
    :param structural_category: structural category of the isoform
    """
    gene_stats[gene]["count"] += 1
    # We only need to know if *at least one* FSM exists, not all of them
    if structural_category == "full-splice_match":
        gene_stats[gene]["has_FSM"] = True


def fsm_gene_classes(gene_stats: defaultdict) -> dict[str, str]:
    """
    FSM class of each gene: A with one isoform, C with several and an FSM, B otherwise.

    :param gene_stats: counts made with add_fsm_gene_stats over all the isoforms
    :return: gene -> class
    """
    # Preclassification of each gene
    gene_class_map = {}
    for gene, stats in gene_stats.items():
        if stats["count"] == 1:
            gene_class_map[gene] = "A"
        elif stats["has_FSM"]:
            gene_class_map[gene] = "C"
        else:
            gene_class_map[gene] = "B"

    return gene_class_map


def classify_fsm(isoforms_info):
    # Use a dict to track only the count and boolean flag per gene
    gene_stats = new_fsm_gene_stats()
    for iso in isoforms_info.values():
        add_fsm_gene_stats(gene_stats, iso.geneName(), iso.structural_category)
    gene_class_map = fsm_gene_classes(gene_stats)

    # Assign class via direct O(1) lookup
    for iso in isoforms_info.values():
        iso.FSM_class = gene_class_map[iso.geneName()]

    return isoforms_info

def ratio_TSS_dict_reading(isoforms_info,ratio_TSS_dict,announce=True):
    if announce:
        qc_logger.info('**** Adding TSS ratio data.')
    # for iso in ratio_TSS_dict:
    #     if iso not in isoforms_info:
    #         qc_logger.warning(f"Isoform {iso} found in ratio TSS file but not in input FASTA/GTF")
    for iso in isoforms_info:
        if iso in ratio_TSS_dict:
            if str(ratio_TSS_dict[iso]['return_ratio']) == 'nan':
                isoforms_info[iso].ratio_TSS = None
            else:
                isoforms_info[iso].ratio_TSS = ratio_TSS_dict[iso]['return_ratio']
        else:
            qc_logger.warning(f"Isoform {iso} not found in ratio TSS file. Assigning value as 1.")
            isoforms_info[iso].ratio_TSS = None
    return isoforms_info

def read_full_length_counts(fl_count: str, counts_design: str | None, min_expression: float) -> dict:
    """
    Read the FL count file once, for full_length_quantification or for several batches of
    isoforms (apply_full_length_counts).

    In a multi-sample file, a sample expresses an isoform when its count is above 0
    (min_expression 0) or reaches min_expression (is_expressed()); prevalence is
    the number of such samples. With counts_design (TSV/CSV file assigning samples
    to experimental groups), prevalence_dict holds the same number over the samples
    of each group, reported as prevalence_<group> columns.

    :return: dict with the sample names ('samples') and, per isoform, the counts ('counts'),
             and for several samples the prevalence overall ('prevalence') and per group
             ('group_prevalence')
    """
    qc_logger.info("**** Reading Full-length read abundance files.")

    # 1. Parse and set the ID as the index for easy lookup
    df = parse_counts(fl_count)
    df.set_index('isoform', inplace=True)

    # 3. Get sample names
    fl_samples = df.columns.tolist()

    # The design was checked against the count file by qc_args_validation; with a
    # single sample it is ignored (prevalence can only be 0 or 1)
    design = {}
    if counts_design is not None and len(fl_samples) > 1:
        design = read_counts_design(counts_design)
    if design:
        qc_logger.info("Counts design: " + ", ".join(f"{g} ({len(s)} samples)" for g, s in design.items()))

    if len(fl_samples) == 1:
        # --- Single Sample Case ---
        qc_logger.info("Single-sample FL count format detected.")
        # Optimization: Convert to dict for O(1) lookup speed inside the loop
        # Result: {'transcript_1': 10, 'transcript_2': 5}
        result = {'samples': fl_samples, 'counts': df[fl_samples[0]].to_dict()}
    else:
        # --- Multi-Sample Case ---
        qc_logger.info("Multi-sample FL count format detected.")
        # Samples where each isoform is expressed, overall and per group
        expressed = is_expressed(df, min_expression)
        # Optimization: Convert to nested dict
        # Result: {'transcript_1': {'SampleA': 10, 'SampleB': 5}, ...}
        result = {'samples': fl_samples, 'counts': df.to_dict('index'),
                  'prevalence': expressed.sum(axis=1).to_dict(),
                  'group_prevalence': {group: expressed[samples].sum(axis=1).to_dict()
                                       for group, samples in design.items()}}

    return result


def apply_full_length_counts(fl_counts: dict, isoforms_info: dict) -> int:
    """
    Assign FL counts and prevalence to some isoforms.

    :param fl_counts: counts read by read_full_length_counts
    :param isoforms_info: dict of isoform -> myQueryTranscripts, updated in place
    :return: number of isoforms missing from the count file (given counts of 0)
    """
    n = 0
    fl_samples = fl_counts['samples']
    fl_count_lookup = fl_counts['counts']
    if len(fl_samples) == 1:
        for iso, obj in isoforms_info.items():
            # .get() handles the lookup safely
            count = fl_count_lookup.get(iso)

            if count is not None:
                obj.FL = count
            else:
                n += 1
                obj.FL = 0
    else:
        prevalence = fl_counts['prevalence']
        group_prevalence = fl_counts['group_prevalence']
        for iso, obj in isoforms_info.items():
            count_data = fl_count_lookup.get(iso)

            if count_data is not None:
                obj.FL_dict = count_data
            else:
                n += 1
                obj.FL_dict = {s: 0 for s in fl_samples}
            # Isoforms missing from the file have no counts, hence prevalence 0
            obj.prevalence = prevalence.get(iso, 0)
            obj.prevalence_dict = {group: counts.get(iso, 0)
                                   for group, counts in group_prevalence.items()}

    return n


def full_length_quantification(fl_count, isoforms_info, counts_design, min_expression):
    """Assign FL counts and prevalence to the isoforms (see read_full_length_counts)."""
    n = apply_full_length_counts(read_full_length_counts(fl_count, counts_design, min_expression),
                                 isoforms_info)

    if n > 0:
        qc_logger.warning(f"{n} isoforms not found in FL count file. Assigned counts as 0.")

    return isoforms_info

def read_isoform_expression(expression: str | None, short_reads: str | None, outdir: str,
                            corrFASTA: str, cpus: int) -> dict | None:
    """
    Read the isoform expression (TPM) from the expression files, or from Kallisto run on the
    short reads.

    :return: dict of isoform -> expression, or None without expression data
    """
    exp_dict = None
    if expression:
        qc_logger.info("**** Reading Isoform Expression Information.")
        exp_dict = expression_parser(expression)
    elif short_reads is not None:
        qc_logger.info("**** Running Kallisto to calculate isoform expressions. ")
        expression_files = kallisto(corrFASTA, short_reads, outdir, cpus)
        exp_dict = expression_parser(expression_files)
    else:
        qc_logger.info("Isoforms expression files not provided.")

    return exp_dict


def add_gene_expression(exp_dict: dict, gene_exp_dict: dict, iso: str, gene: str) -> None:
    """
    Add the expression of one isoform to its gene (isoforms missing from the expression data
    get 0). The sums are made in the order of the calls, so the gene totals are the same
    floating-point numbers only when the isoforms come in the same order.

    :param exp_dict: isoform -> expression, completed in place
    :param gene_exp_dict: gene -> expression, updated in place
    :param iso: isoform id
    :param gene: its gene name (geneName())
    """
    if iso not in exp_dict:
        exp_dict[iso] = 0
        qc_logger.warning(f"Isoform {iso} not found in expression matrix. Assigning TPM of 0.")
    if gene not in gene_exp_dict:
        gene_exp_dict[gene] = exp_dict[iso]
    else:
        gene_exp_dict[gene] = gene_exp_dict[gene]+exp_dict[iso]


def assign_expression(isoforms_info: dict, exp_dict: dict | None, gene_exp_dict: dict | None) -> None:
    """
    Add expression information to isoforms_info (nothing without expression data).

    :param isoforms_info: dict of isoform -> myQueryTranscripts, updated in place
    :param exp_dict: isoform -> expression, completed by add_gene_expression
    :param gene_exp_dict: gene -> expression over all the isoforms
    """
    for iso in isoforms_info:
        gene = isoforms_info[iso].geneName()
        if exp_dict is not None and gene_exp_dict is not None:
            isoforms_info[iso].gene_exp = gene_exp_dict[gene]
            isoforms_info[iso].iso_exp  = exp_dict[iso]


def isoform_expression_info(isoforms_info,expression,short_reads,outdir,corrFASTA,cpus):
    exp_dict = read_isoform_expression(expression, short_reads, outdir, corrFASTA, cpus)
    gene_exp_dict = None
    if exp_dict is not None:
        gene_exp_dict = {}
        for iso in isoforms_info:
            add_gene_expression(exp_dict, gene_exp_dict, iso, isoforms_info[iso].geneName())
    assign_expression(isoforms_info, exp_dict, gene_exp_dict)
    return isoforms_info


def isoforms_junctions(isoforms_info, reader):
    # Read the junction information to fill in several remaining unfilled fields in classification
    # (1) "canonical": is "canonical" if all junctions are canonical, otherwise "non_canonical"
    # (2) "bite": is TRUE if any of the junction "bite_junction" field is TRUE
    # (3) "min_intron_length": length of the shortest intron of the isoform

    sj_covs_by_isoform = defaultdict(lambda: [])  # pbid --> list of total_cov for each junction so we can calculate SD later
    for r in reader:
        # The object of the isoform is looked up once per junction row
        info = isoforms_info[r['isoform']]
        # only need to do assignment if:
        # (1) the .canonical field is still "NA"
        # (2) the junction is non-canonical
        canonical = r['canonical']
        assert canonical in ('canonical', 'non_canonical')
        if (info.all_canonical is None) or (canonical == 'non_canonical'):
            info.all_canonical = canonical

        bite = r['bite_junction']
        if (info.bite is None) or (bite == 'TRUE'):
            info.bite = bite

        # junction coordinates are the 1-based first and last intronic bases
        intron_length = int(r['genomic_end_coord']) - int(r['genomic_start_coord']) + 1
        if (info.min_intron_length is None) or (info.min_intron_length > intron_length):
            info.min_intron_length = intron_length

        if r['indel_near_junct'] == 'TRUE':
            if info.n_indels_junc is None:
                info.n_indels_junc = 0
            info.n_indels_junc += 1

        # min_cov: min( total_cov[j] for each junction j in this isoform )
        # min_cov_pos: the junction [j] that attributed to argmin(total_cov[j])
        # min_sample_cov: min( sample_cov[j] for each junction in this isoform )
        # sd_cov: sd( total_cov[j] for each junction j in this isoform )
        if r['sample_with_cov'] != 'NA':
            sample_with_cov = int(r['sample_with_cov'])
            if (info.min_sample_cov is None) or (info.min_sample_cov > sample_with_cov):
                info.min_sample_cov = sample_with_cov

        if r['total_coverage_unique'] != 'NA':
            total_cov = int(r['total_coverage_unique'])
            sj_covs_by_isoform[r['isoform']].append(total_cov)
            if (info.min_cov is None) or (info.min_cov > total_cov):
                info.min_cov = total_cov
                info.min_cov_pos = r['junction_number']


    for pbid, covs in sj_covs_by_isoform.items():
        isoforms_info[pbid].sd_cov = pstdev(covs)
    return isoforms_info