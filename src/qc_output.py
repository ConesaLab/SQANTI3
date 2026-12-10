import bisect
from collections import defaultdict
from csv import DictReader, DictWriter, reader, writer
import os, sys
import pickle
from itertools import chain

from bx.intervals import Interval
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pa_csv
import pyarrow.parquet as pq

from src.utilities.cupcake.io.GFF import collapseGFFReader, write_collapseGFF_format
from src.commands import (
    RSCRIPTPATH, RSCRIPT_QC_REPORT, RSCRIPT_TUSCO_REPORT, run_command

)
from src.config import utilitiesPath
from src.helpers import NOVEL_GENE_CATEGORIES, get_isoform_hits_name, get_omitted_name
from src.module_logging import qc_logger
from src.utils import find_closest_in_list

# Values that pandas reads as missing by default (pandas STR_NA_VALUES): the nulls of a table
# written in Parquet, so that it reads as its text does
PANDAS_NA_VALUES = ['', '#N/A', '#N/A N/A', '#NA', '-1.#IND', '-1.#QNAN', '-NaN', '-nan', '1.#IND',
                    '1.#QNAN', '<NA>', 'N/A', 'NA', 'NULL', 'NaN', 'None', 'n/a', 'nan', 'null']
# Bytes of text parsed at a time when a table is written in Parquet: with larger blocks, or
# with the threads of the pyarrow reader (which parse blocks ahead), the conversion of the
# junctions of 2.1 M reads (1.2 GB) peaked at 1.4-2.0 GB instead of 0.38 GB, in the same time
PARQUET_BLOCK_BYTES = 4 << 20
# Most rows in a row group of a table written in Parquet
PARQUET_ROW_GROUP_ROWS = 1 << 20

def write_omitted_isoforms(isoforms_info, outdir,prefix,min_ref_len,is_fusion,header=None):
    if min_ref_len > 0 and not is_fusion:
        omitted_name = get_omitted_name(outdir,prefix)
        # Header taken before any isoform is removed (or given), so that the
        # file is still written when no isoform is omitted
        if header is None:
            header = next(iter(isoforms_info.values())).as_dict().keys()
        omitted_iso = {key: isoforms_info[key] for key in isoforms_info 
                       if isoforms_info[key].ref_length is not None and int(isoforms_info[key].ref_length) <= int(min_ref_len)}
        
        for key in omitted_iso:
            del isoforms_info[key]
        
        omitted_keys = sorted(omitted_iso.keys(), key=lambda x: (omitted_iso[x].chrom, omitted_iso[x].isoform))
        
        with open(omitted_name, 'w') as h:
            fout_omitted = DictWriter(h, fieldnames=list(header), delimiter='\t')
            fout_omitted.writeheader()
            for key in omitted_keys:
                fout_omitted.writerow(omitted_iso[key].as_dict())
    
    return isoforms_info

def write_classification_output(isoforms_info, outputClassPath):
    with open(outputClassPath, 'w') as h:
        header = next(iter(isoforms_info.values())).as_dict().keys() 
        fout_class = DictWriter(h, fieldnames=list(header), delimiter='\t')
        fout_class.writeheader()
        for iso_key in isoforms_info.keys():
            fout_class.writerow(isoforms_info[iso_key].as_dict())

def write_junction_output(outputJuncPath, RTS_info, fields_junc_cur, junction_files=None,
                          remove_tables=False):
    """
    fields_junc_cur is the header of the _tmp file in both callers, so each
    junction is read and written as a list, in the same column order, instead
    of building a dict for it. Empty lines are skipped and short rows padded,
    as DictReader and DictWriter did.

    The tables in junction_files (default: the _tmp file) are written one after the other,
    each without its header, as one table. With remove_tables, each one is removed as soon
    as it is written, so that the disk does not hold the junctions twice.

    A line without quotes is split on tabs and written joined by tabs, which is what the
    csv reader and writer do with it, without their cost per field; from the first line
    with a quote on, the rest of that table goes through the csv reader.
    """
    if junction_files is None:
        junction_files = [outputJuncPath + "_tmp"]
    with open(outputJuncPath, 'w') as h:
        fout_junc = writer(h, delimiter='\t')
        fout_junc.writerow(fields_junc_cur)
        column = None
        for path in junction_files:
            with open(path) as tmp:
                header = next(reader([tmp.readline()], delimiter='\t'), None)
                if column is None:
                    column = {field: i for i, field in enumerate(header or fields_junc_cur)}
                    isoform_col = column['isoform']
                    number_col = column['junction_number']
                    rts_col = column['RTS_junction']
                    n_cols = len(column)
                quoted = None
                for line in tmp:
                    if '"' in line:
                        quoted = line
                        break
                    r = line.rstrip('\n').split('\t') if line != '\n' else []
                    if r:
                        r += [''] * (n_cols - len(r))
                        # RTS_info only holds isoforms with at least one RT-switching junction
                        r[rts_col] = 'TRUE' if r[number_col] in RTS_info.get(r[isoform_col], ()) else 'FALSE'
                        if len(r) > 1:
                            h.write('\t'.join(r) + '\r\n')
                        else:
                            fout_junc.writerow(r)
                if quoted is not None:
                    for r in reader(chain([quoted], tmp), delimiter='\t'):
                        if r:
                            r += [''] * (n_cols - len(r))
                            r[rts_col] = 'TRUE' if r[number_col] in RTS_info.get(r[isoform_col], ()) else 'FALSE'
                            fout_junc.writerow(r)
            if remove_tables:
                os.remove(path)


def _text_column_types(txt_paths: list[str], names: list[str]) -> dict:
    """
    Arrow type of each column of a tab-separated table, as pandas infers it from the whole
    table, which may be split in several files with the same header (the junctions of the
    chunks). Each block of about PARQUET_BLOCK_BYTES is parsed on its own (pyarrow fixes the
    types of a streamed table on its first block) and the types of the blocks are joined:
    integers with decimals are float64, any other mix is text. A column without any value
    is float64, as pandas reads it, and the columns of a table without rows are text.

    :param txt_paths: tab-separated tables, each with a header line
    :param names: names of their columns, in order
    :return: dict of column name -> pyarrow DataType (int64, float64, bool or string)
    """
    seen = {name: set() for name in names}
    n_rows = 0
    options = {
        'read_options': pa_csv.ReadOptions(column_names=names),
        'parse_options': pa_csv.ParseOptions(delimiter='\t'),
        'convert_options': _text_convert_options()}
    for txt_path in txt_paths:
        with open(txt_path, 'rb') as handle:
            handle.readline()
            data = b''
            more = True
            while more:
                block = handle.read(PARQUET_BLOCK_BYTES)
                more = bool(block)
                data += block
                # Blocks end at a line end, so that no row is split between two of them
                cut = data.rfind(b'\n') + 1 if more else len(data)
                if data[:cut].strip():
                    table = pa_csv.read_csv(pa.BufferReader(data[:cut]), **options)
                    n_rows += table.num_rows
                    for name, column_type in zip(table.column_names, table.schema.types):
                        if not pa.types.is_null(column_type):
                            seen[name].add(column_type)
                data = data[cut:]
    result = {}
    for name in names:
        types = seen[name]
        if n_rows == 0:
            result[name] = pa.string()
        elif not types:
            result[name] = pa.float64()
        elif types == {pa.int64()}:
            result[name] = pa.int64()
        elif types <= {pa.int64(), pa.float64()}:
            result[name] = pa.float64()
        elif types == {pa.bool_()}:
            result[name] = pa.bool_()
        else:
            result[name] = pa.string()

    return result


def _text_convert_options(column_types: dict | None = None) -> pa_csv.ConvertOptions:
    """
    How pyarrow converts the values of a SQANTI3 text table as pandas reads them: the values
    pandas reads as missing are null, only True/False words are booleans and no text is a
    date.

    :param column_types: dict of column name -> pyarrow DataType, or None to infer them
    :return: pyarrow CSV conversion options
    """
    result = pa_csv.ConvertOptions(
        column_types=column_types, null_values=PANDAS_NA_VALUES, strings_can_be_null=True,
        true_values=['True', 'TRUE', 'true'], false_values=['False', 'FALSE', 'false'],
        timestamp_parsers=[])

    return result


def write_table_parquet(txt_path: str, parquet_path: str, group_column: str = 'chrom') -> None:
    """
    Write a tab-separated table (the classification or the junctions) in Parquet, with zstd,
    so that pandas reads it with the columns, types and missing values it reads from the
    text. The types are those of the whole table (_text_column_types), and the rows are
    then converted and written one block of text at a time. A row group holds the rows of one
    run of group_column (at most PARQUET_ROW_GROUP_ROWS), so that a reader can take the rows
    of one chromosome from the row group statistics.

    :param txt_path: tab-separated table with a header line
    :param parquet_path: Parquet file to write
    :param group_column: column whose runs of equal values start a new row group
    """
    with open(txt_path) as handle:
        names = handle.readline().rstrip('\r\n').split('\t')
    column_types = _text_column_types([txt_path], names)
    schema = pa.schema([(name, column_types[name]) for name in names])
    reader = pa_csv.open_csv(txt_path,
                             read_options=pa_csv.ReadOptions(block_size=PARQUET_BLOCK_BYTES,
                                                             use_threads=False),
                             parse_options=pa_csv.ParseOptions(delimiter='\t'),
                             convert_options=_text_convert_options(column_types))
    _write_batches_parquet(reader, schema, parquet_path, group_column)


def _write_batches_parquet(batches, schema: pa.Schema, parquet_path: str,
                           group_column: str) -> None:
    """
    Write record batches to a Parquet file (zstd), with a row group for each run of
    group_column, of at most PARQUET_ROW_GROUP_ROWS rows.

    :param batches: iterable of pyarrow RecordBatch with the given schema
    :param schema: schema of the batches and of the file
    :param parquet_path: Parquet file to write
    :param group_column: column whose runs of equal values start a new row group
    """
    parquet_writer = pq.ParquetWriter(parquet_path, schema, compression='zstd')
    pending = []
    n_pending = 0
    current = None
    for batch in batches:
        groups = batch.column(group_column).to_numpy(zero_copy_only=False)
        bounds = [0, *(np.flatnonzero(groups[1:] != groups[:-1]) + 1).tolist(), len(groups)]
        for start, end in zip(bounds[:-1], bounds[1:]):
            if pending and (groups[start] != current or n_pending >= PARQUET_ROW_GROUP_ROWS):
                parquet_writer.write_table(pa.Table.from_batches(pending),
                                           row_group_size=PARQUET_ROW_GROUP_ROWS)
                pending, n_pending = [], 0
            pending.append(batch.slice(start, end - start))
            n_pending += end - start
            current = groups[start]
    if pending:
        parquet_writer.write_table(pa.Table.from_batches(pending),
                                   row_group_size=PARQUET_ROW_GROUP_ROWS)
    parquet_writer.close()


def _has_rows(txt_path: str) -> bool:
    """
    Whether a tab-separated table with a header line has any line after it.

    :param txt_path: table file
    :return: True if a line follows the header
    """
    with open(txt_path, 'rb') as handle:
        handle.readline()
        result = bool(handle.read(1 << 16).strip())

    return result


def write_junction_parquet(parquet_path: str, RTS_info: dict, fields_junc_cur: list[str],
                           junction_files: list[str] | None = None,
                           remove_tables: bool = False) -> None:
    """
    Write the final junctions in Parquet straight from the junction tables of the
    classification, without the text table: the Parquet table that write_table_parquet
    writes from the table of write_junction_output. The types of the columns are those of
    all the tables together (RTS_junction is boolean), and each table is then converted one
    block at a time, its RTS_junction set from RTS_info.

    :param parquet_path: Parquet file to write
    :param RTS_info: isoform -> junction numbers with RT-switching (isoforms without any may
        be absent)
    :param fields_junc_cur: header of the junction tables, as write_junction_output writes it
    :param junction_files: junction tables in output order (default: the _tmp table of the
        junctions)
    :param remove_tables: remove each table once it is written
    """
    if junction_files is None:
        junction_files = [os.path.splitext(parquet_path)[0] + ".txt_tmp"]
    names = list(fields_junc_cur)
    tables = [path for path in junction_files if _has_rows(path)]
    column_types = _text_column_types(tables, names)
    # TRUE/FALSE in every row; a table without rows is text, as from its text table
    if tables:
        column_types['RTS_junction'] = pa.bool_()
    schema = pa.schema([(name, column_types[name]) for name in names])
    rts_index = names.index('RTS_junction')
    rts_keys = pa.array([f"{isoform}\t{number}" for isoform, numbers in RTS_info.items()
                         for number in numbers], pa.string())

    def _batches():
        """Batches of every table, with their RT-switching flags."""
        for path in junction_files:
            if path in tables:
                reader = pa_csv.open_csv(
                    path,
                    read_options=pa_csv.ReadOptions(block_size=PARQUET_BLOCK_BYTES,
                                                    use_threads=False),
                    parse_options=pa_csv.ParseOptions(delimiter='\t'),
                    convert_options=_text_convert_options(
                        {**column_types, 'RTS_junction': pa.string()}))
                for batch in reader:
                    keys = pc.binary_join_element_wise(
                        pc.cast(batch.column('isoform'), pa.string()),
                        pc.cast(batch.column('junction_number'), pa.string()), '\t')
                    columns = batch.columns
                    columns[rts_index] = pc.fill_null(pc.is_in(keys, value_set=rts_keys),
                                                      False)
                    yield pa.RecordBatch.from_arrays(columns, schema=schema)
            if remove_tables:
                os.remove(path)

    _write_batches_parquet(_batches(), schema, parquet_path, 'chrom')


def write_isoform_hits(outdir,prefix, isoforms_info):
    fields_hits = ['Isoform', 'Isoform_length', 'Isoform_exon_number', 'Hit', 'Hit_length', 'Hit_exon_number', 'Match', 'Diff_to_TSS', 'Diff_to_TTS', 'Matching_type']
    isoform_hits_name = get_isoform_hits_name(outdir, prefix)
    with open(isoform_hits_name, 'w') as h:
        fout_hits = DictWriter(h, fieldnames=fields_hits, delimiter='\t')
        fout_hits.writeheader()
        data = sorted(DictReader(open(isoform_hits_name+"_tmp"), delimiter='\t'), key=lambda row: row['Isoform'])
        for r in data:
            r['Matching_type'] = 'primary' if r['Hit'] in isoforms_info[r['Isoform']].transcripts else 'secondary'
            fout_hits.writerow(r)
    os.remove(isoform_hits_name+'_tmp')

def generate_report(saturation,report, outputClassPath, outputJuncPath, cpus=1):
    """
    Run the R script of the SQANTI3 QC report. With more than one CPU, the report builds its
    interactive plots in parallel (same report content).
    """
    qc_logger.info("**** Generating SQANTI3 report.")
    cmd = f"{RSCRIPTPATH} {RSCRIPT_QC_REPORT} {outputClassPath} {outputJuncPath} {utilitiesPath} {saturation} {report} {cpus}"
    logFile = f"{os.path.dirname(outputClassPath)}/logs/final_report.log"
    run_command(cmd,qc_logger,logFile,"SQANTI3 report")

def generate_tusco_report(tusco, outputClassPath, sample_gtf_file, reference_gtf_file):
    """
    Generates the TUSCO benchmarking report using the provided classification file, sample GTF, and reference GTF.
    """
    # Log to the configured handlers (StreamHandler defaults to stderr)
    qc_logger.info("Generating TUSCO report....")
    # Use species-specific TUSCO TSV (no longer depend on TUSCO GTF files)
    tusco_ref = os.path.join(utilitiesPath, "report_qc", f"tusco_{tusco}.tsv")
    if not os.path.exists(tusco_ref):
        qc_logger.error(
            f"TUSCO reference TSV not found for species '{tusco}'. Searched: {tusco_ref}"
        )
        raise FileNotFoundError("Missing TUSCO TSV reference file")
    else:
        qc_logger.info(f"Using TUSCO TSV reference: {tusco_ref}")
    # map species to genome assembly used by Gviz
    genome = {
        "human": "hg38",
        "mouse": "mm10",
    }.get(tusco, "hg38")
    # RSCRIPT_TUSCO_REPORT already contains utilitiesPath; don't prefix again
    cmd = (
        f"{RSCRIPTPATH} {RSCRIPT_TUSCO_REPORT} "
        f"{outputClassPath} {tusco_ref} {sample_gtf_file} {reference_gtf_file} {utilitiesPath} {genome}"
    )
    logFile = f"{os.path.dirname(outputClassPath)}/logs/tusco_report.log"
    # TUSCO is optional; if it fails (e.g., no matches), continue pipeline
    run_command(cmd, qc_logger, logFile, "TUSCO report", fail_ok=True)

def cleanup(outputClassPath, outputJuncPath):
    qc_logger.info("Removing temporary files.")
    try:
        os.remove(outputClassPath+"_tmp")
    except FileNotFoundError:
        pass
    try:
        os.remove(outputJuncPath+"_tmp")
    except FileNotFoundError:
        pass

    
def save_isoforms_info(isoforms_info,junctions_header, outdir, prefix):
    """
    Save, for the run that combines the chunks, where the isoforms classified in this chunk
    were written (isoforms_info: what isoform_classification_pipeline returns) and the header
    of its junction table.
    """
    qc_logger.info("Saving isoforms_info object to file.")
    with open(os.path.join(outdir, f"{prefix}.isoforms_info.pkl"), 'wb') as h:
        pickle.dump(isoforms_info, h)
        pickle.dump(junctions_header, h)


def spill_isoforms(isoforms_info: dict, path: str) -> None:
    """
    Write classified isoforms to a temporary file, after a summary of them (id, gene name or
    None for the isoforms that get a novel gene, structural category) that read_spilled_summary
    reads alone, to make the per-gene totals without loading the isoforms.

    :param isoforms_info: dict of isoform -> myQueryTranscripts
    :param path: file to write
    """
    summary = [(iso, None if hit.structural_category in NOVEL_GENE_CATEGORIES else hit.geneName(),
                hit.structural_category) for iso, hit in isoforms_info.items()]
    with open(path, 'wb') as h:
        pickle.dump(summary, h, protocol=pickle.HIGHEST_PROTOCOL)
        pickle.dump(isoforms_info, h, protocol=pickle.HIGHEST_PROTOCOL)


def read_spilled_summary(path: str) -> list[tuple[str, str | None, str]]:
    """
    The summary written first by spill_isoforms.

    :param path: file written by spill_isoforms
    :return: list of (isoform, gene name or None, structural category), in file order
    """
    with open(path, 'rb') as h:
        result = pickle.load(h)

    return result


def read_spilled_isoforms(path: str) -> dict:
    """
    The isoforms written by spill_isoforms.

    :param path: file written by spill_isoforms
    :return: dict of isoform -> myQueryTranscripts, in file order
    """
    with open(path, 'rb') as h:
        pickle.load(h)
        result = pickle.load(h)

    return result


class IsoformOutputInfo(object):
    """
    What write_collapsed_GFF_with_CDS and write_isoform_hits read of an isoform, kept once the
    rest of it has been written to the classification.
    """
    __slots__ = ('gene', 'coding', 'CDS_genomic_start', 'CDS_genomic_end', 'transcripts')

    def __init__(self, isoform_hit, keep_transcripts: bool = True) -> None:
        """
        :param isoform_hit: myQueryTranscripts with its final gene names
        :param keep_transcripts: whether to keep its reference transcripts (isoform hits)
        """
        self.gene = isoform_hit.geneName()
        self.coding = isoform_hit.coding
        self.CDS_genomic_start = isoform_hit.CDS_genomic_start
        self.CDS_genomic_end = isoform_hit.CDS_genomic_end
        self.transcripts = isoform_hit.transcripts if keep_transcripts else None

    def geneName(self) -> str:
        """Gene name, as myQueryTranscripts.geneName()."""
        result = self.gene

        return result

def write_collapsed_GFF_with_CDS(isoforms_info, input_gff, output_gff):
    """
    Augment a collapsed GFF with CDS information
    *NEW* Also, change the "gene_id" field to use the classification result
    :param isoforms_info: dict of id -> QueryTranscript
    :param input_gff:  input GFF filename
    :param output_gff: output GFF filename
    """
    with open(output_gff, 'w') as f:
        reader = collapseGFFReader(input_gff)
        for r in reader:
            # Fix negative strand coordinates
            if r.strand == '-': 
                r.start, r.end =  r.ref_exons[-1].start, r.ref_exons[0].end # Positions get shifted by 1
                r.ref_exons.reverse() # Fix the reference exons 
            r.geneid = isoforms_info[r.seqid].geneName()  # set the gene name
            r.cds_exons = []
            if isoforms_info[r.seqid].coding == "coding": # has ORF prediction for this isoform
                s = isoforms_info[r.seqid].CDS_genomic_start  # could be 'NA'
                e = isoforms_info[r.seqid].CDS_genomic_end    # could be 'NA'
                if r.strand == '+':
                    assert s < e
                    s = s - 1 # make it 0-based
                else:
                    assert e < s
                    s, e = e, s
                    s = s - 1 # make it 0-based
                # TODO: change the loop to a binary search (reduces complexity) 
                # TODO: Include more checks into the intervals, with an equal condition
                for i,exon in enumerate(r.ref_exons):
                    if exon.end > s: break
                r.cds_exons = [Interval(s, min(e,exon.end))]
                for exon in r.ref_exons[i+1:]:
                    if exon.start > e: break
                    r.cds_exons.append(Interval(exon.start, min(e, exon.end)))
            write_collapseGFF_format(f, r)

def append_isoform_hit(isoform_hits_name,data_list):
    """
    Append one isoform hit to the temporary file.
    :param isoform_hits_name: Name of the file to write the hits to.
    :param data_list: List of data to write.
    """
    with open(isoform_hits_name+'_tmp', 'a') as out_file:
        tsv_writer = writer(out_file, delimiter='\t')
        tsv_writer.writerow(data_list)


class JunctionWriter(object):
    """
    Writes junction rows (dicts) in the column order of fieldnames, as csv.DictWriter does
    (missing keys as empty fields), without its per-row check for unknown keys: the junction
    file has one row per junction of every query, and that check was a noticeable share of
    the time spent writing it.
    """
    def __init__(self, handle, fieldnames, delimiter='\t'):
        self.fieldnames = list(fieldnames)
        self.writer = writer(handle, delimiter=delimiter)

    def writeheader(self):
        self.writer.writerow(self.fieldnames)

    def writerow(self, row):
        self.writer.writerow([row.get(name, '') for name in self.fieldnames])


class JunctionRows(list):
    """
    Takes the junction rows of write_junction_info in a list instead of writing them, so that
    --classification_only summarises the junctions of each isoform (isoforms_junctions) without
    writing the junctions file.
    """
    writerow = list.append


def write_junction_info(trec, junctions_by_chr, accepted_canonical_sites, indelInfo, genome_dict,
                        fout, covInf=None, covNames=None, phyloP_reader=None, site_cache=None):
    """
    :param trec: query isoform genePredRecord
    :param junctions_by_chr: dict of chr -> {'donors': <sorted list of donors>, 'acceptors': <sorted list of acceptors>, 'da_pairs': <sorted list of junctions>}
    :param accepted_canonical_sites: list of accepted canonical splice sites
    :param indelInfo: indels near junction information, dict of pbid --> list of junctions near indel (in Interval format)
    :param genome_dict: genome fasta dict
    :param fout: JunctionWriter (or csv.DictWriter) handle
    :param covInf: (optional) junction coverage information, dict of (chrom,strand) -> (0-based start,1-based end) -> dict of {sample -> (unique, multi) read count}
    :param covNames: (optional) list of sample names for the junction coverage information
    :param phyloP_reader: (optional) dict of (chrom,0-based coord) --> phyloP score
    :param site_cache: (optional) dict shared by the calls of one chromosome, filled with
                       (chrom, strand, start, end) -> (junction category, distances to the
                       closest reference sites, splice site) of each junction seen

    Write a record for each junction in query isoform
    """
    # go through each trec junction
    for junction_index, (d, a) in enumerate(trec.junctions):
        # The values that depend only on the junction, not on the query, are worked out
        # once per junction: on millions of reads each junction is found in many queries
        site_key = (trec.chrom, trec.strand, d, a)
        if site_cache is not None and site_key in site_cache:
            junction_cat, min_diff_s, min_diff_e, splice_site = site_cache[site_key]
        else:
            # NOTE: donor just means the start, not adjusted for strand
            # Check if the chromosome of the transcript has any annotation by the reference
            # create a list in case there are chromosomes present in the input but not in the annotation dictionary junctions_by_chr
            missing_chr=[]
            junction_cat = "novel"
            if (trec.chrom in junctions_by_chr) and (trec.chrom not in missing_chr):

                # da_pairs is a sorted list: a binary search instead of a scan of
                # every reference junction of the chromosome and strand
                da_pairs = junctions_by_chr[trec.chrom]['da_pairs'][trec.strand]
                i = bisect.bisect_left(da_pairs, (d,a))
                if i < len(da_pairs) and da_pairs[i] == (d,a):
                    junction_cat = "known"
                    min_diff_s = min_diff_e = 0
                else:
                    # Find the closest junction start site
                    min_diff_s = -find_closest_in_list(junctions_by_chr[trec.chrom]['donors'], d)
                    # find the closest junction end site
                    min_diff_e = find_closest_in_list(junctions_by_chr[trec.chrom]['acceptors'], a)
            
            else:
                # if there is no record in the reference of junctions in this chromosome, minimum distances will be NA
                # add also new chromosome to the junctions_by_chr with one dummy SJ d=1, a=2
                if trec.chrom not in missing_chr:
                    missing_chr.append(trec.chrom)
                min_diff_s = float("NaN")
                min_diff_e = float("NaN")

            splice_site = trec.get_splice_site(genome_dict, junction_index)
            if site_cache is not None:
                site_cache[site_key] = (junction_cat, min_diff_s, min_diff_e, splice_site)

        indel_near_junction = "NA"
        if indelInfo is not None:
            indel_near_junction = "TRUE" if (trec.id in indelInfo and Interval(d,a) in indelInfo[trec.id]) else "FALSE"

        sample_cov = defaultdict(lambda: (0,0))  # sample -> (unique, multi) count for this junction
        if covInf is not None:
            sample_cov = covInf[(trec.chrom, trec.strand)][(d,a)]

        # if phyloP score dict exists, give the triplet score of (last base in donor exon), donor site -- similarly for acceptor
        phyloP_start, phyloP_end = 'NA', 'NA'
        if phyloP_reader is not None:
            phyloP_start = ",".join([str(x) for x in [phyloP_reader.get_pos(trec.chrom, d-1), phyloP_reader.get_pos(trec.chrom, d), phyloP_reader.get_pos(trec.chrom, d+1)]])
            phyloP_end = ",".join([str(x) for x in [phyloP_reader.get_pos(trec.chrom, a-1), phyloP_reader.get_pos(trec.chrom, a),
                                              phyloP_reader.get_pos(trec.chrom, a+1)]])

        qj = {'isoform': trec.id,
              'junction_number': "junction_"+str(junction_index+1),
              "chrom": trec.chrom,
              "strand": trec.strand,
              "genomic_start_coord": d+1,  # write out as 1-based start
              "genomic_end_coord": a,      # already is 1-based end
              "transcript_coord": "?????",  # this is where the exon ends w.r.t to id sequence, ToDo: implement later
              "junction_category": junction_cat,
              "start_site_category": "known" if min_diff_s==0 else "novel",
              "end_site_category": "known" if min_diff_e==0 else "novel",
              "diff_to_Ref_start_site": min_diff_s if min_diff_s==min_diff_s else "NA", # check if min_diff is actually nan
              "diff_to_Ref_end_site": min_diff_e if min_diff_e==min_diff_e else "NA",   # check if min_diff is actually nan
              "bite_junction": "TRUE" if ((min_diff_s<0 or min_diff_e<0) and not(min_diff_s>0 or min_diff_e>0)) else "FALSE",
              "splice_site": splice_site,
              "canonical": "canonical" if splice_site in accepted_canonical_sites else "non_canonical",
              "RTS_junction": "????", # First write ???? in _tmp, later is TRUE/FALSE
              "indel_near_junct": indel_near_junction,
              "phyloP_start": phyloP_start,
              "phyloP_end": phyloP_end,
              "sample_with_cov": sum([cov_uniq>0 for (cov_uniq,_) in sample_cov.values()]) if covInf is not None else "NA",
              "total_coverage_unique": sum([cov_uniq for (cov_uniq,_ ) in sample_cov.values()]) if covInf is not None else "NA",
              "total_coverage_multi": sum([cov_multi for (_,cov_multi ) in sample_cov.values()]) if covInf is not None else "NA"}

        if covInf is not None:
            for sample in covNames:
                cov_uniq, cov_multi = sample_cov[sample]
                qj[sample+'_unique'] = str(cov_uniq)
                qj[sample+'_multi'] = str(cov_multi)

        fout.writerow(qj)
