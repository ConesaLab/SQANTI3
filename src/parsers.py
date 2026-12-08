import os
import sys
import glob
import mmap
import pickle
import re
import csv
import subprocess
import tempfile

import numpy as np
import pandas as pd

from collections import defaultdict
from collections.abc import Mapping
from bx.intervals.intersection import IntervalTree
from statistics import mean
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.utilities.cupcake.sequence.STAR import STARJunctionReader
from src.utilities.cupcake.io.GFF import collapseGFFReader

from src.config import EXP_KALLISTO_HEADERS, EXP_RSEM_HEADERS, seqid_fusion
from src.qc_classes import genePredReader, myQueryProteins
from src.utils import mergeDict, flatten
from src.module_logging import qc_logger
from src.commands import run_command
#from src.commands import GTF2GENEPRED_PROG


class IndexedFastaRecord(object):
    """
    One sequence of an IndexedGenome, used like the Bio SeqRecord it replaces:
    len(record), record.name, record.seq[a:b] (a Bio Seq) and record[a:b] (a SeqRecord).
    The bases are read from the mapped file only when a slice is asked for.
    """
    __slots__ = ('genome', 'name', 'length')

    def __init__(self, genome, name, length):
        self.genome = genome
        self.name = name
        self.length = length

    def __len__(self):
        return self.length

    @property
    def id(self):
        return self.name

    @property
    def seq(self):
        return _IndexedFastaSeq(self)

    def __getitem__(self, key):
        return SeqRecord(self.seq[key], id=self.name, name=self.name)


class _IndexedFastaSeq(object):
    """Lazy sequence of an IndexedFastaRecord: slicing it returns a Bio Seq."""
    __slots__ = ('record',)

    def __init__(self, record):
        self.record = record

    def __len__(self):
        return self.record.length

    def __getitem__(self, key):
        record = self.record
        if isinstance(key, slice):
            return Seq(record.genome.fetch(record.name, key))
        # A single base, as Bio Seq returns it (a one-letter str)
        return record.genome.fetch(record.name, slice(key, key + 1 if key != -1 else None))


class IndexedGenome(Mapping):
    """
    Genome FASTA read through its samtools .fai index and a read-only memory map, in place of
    a dict of chromosome --> SeqRecord with the whole genome in memory. Only the windows that
    SQANTI3 looks at (splice sites, the bases around the TSS and TTS, RT-switching repeats) are
    read, so the genome no longer takes about one byte of memory per base, and forked chunk
    workers share the mapped pages instead of copying them.
    """

    def __init__(self, fasta, fai):
        self.fasta = fasta
        # name --> (length, offset of the first base, bases per line, bytes per line)
        self.index = {}
        with open(fai) as handle:
            for line in handle:
                name, length, offset, line_bases, line_bytes = line.rstrip('\n').split('\t')[:5]
                self.index[name] = (int(length), int(offset), int(line_bases), int(line_bytes))
        self._map = None

    def _mapped(self):
        # Opened on first use, so the object can be pickled by a non-fork start method
        if self._map is None:
            with open(self.fasta, 'rb') as handle:
                self._map = mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)
        return self._map

    def __getstate__(self):
        return {'fasta': self.fasta, 'index': self.index, '_map': None}

    def __getitem__(self, name):
        return IndexedFastaRecord(self, name, self.index[name][0])

    def __iter__(self):
        return iter(self.index)

    def __len__(self):
        return len(self.index)

    def fetch(self, name, window):
        """
        Bases of a sequence in a slice, with the same meaning as slicing a Python str
        (negative or out-of-range ends included).

        :param name: sequence name
        :param window: slice of 0-based positions
        :return: str with the bases, in the case they have in the FASTA file
        """
        length, offset, line_bases, line_bytes = self.index[name]
        start, stop, step = window.indices(length)
        if stop <= start:
            return ''
        first = offset + (start // line_bases) * line_bytes + start % line_bases
        last = offset + ((stop - 1) // line_bases) * line_bytes + (stop - 1) % line_bases
        bases = self._mapped()[first:last + 1].replace(b'\n', b'').replace(b'\r', b'')
        return bases.decode('ascii')[::step]


def read_genome(fasta, out_dir, logger=qc_logger):
    """
    Open the genome FASTA for SQANTI3: an IndexedGenome when the file has, or can be given,
    a samtools .fai index; otherwise (a compressed FASTA, lines of uneven length, repeated
    names...) the whole genome is read into a dict of name --> SeqRecord, as before.

    A missing or outdated index is built with samtools faidx next to the FASTA, or in out_dir
    when the FASTA folder cannot be written.

    :param fasta: path to the genome FASTA
    :param out_dir: folder for an index that cannot be written next to the FASTA
    :return: dict-like of sequence name --> record (len(), .seq slicing and record slicing)
    """
    from src.commands import SAMTOOLS_PROG

    logger.info(f"Reading genome fasta {fasta}")
    genome = None
    fai = None
    if not fasta.endswith('.gz'):
        candidates = [fasta + '.fai', os.path.join(out_dir, os.path.basename(fasta) + '.fai')]
        fasta_time = os.path.getmtime(fasta)
        fai = next((path for path in candidates
                    if os.path.exists(path) and os.path.getmtime(path) >= fasta_time), None)
        for path in candidates:
            if fai is None:
                try:
                    result = subprocess.run([SAMTOOLS_PROG, 'faidx', fasta, '--fai-idx', path],
                                            capture_output=True, text=True)
                except FileNotFoundError:
                    result = None
                if result is not None and result.returncode == 0:
                    fai = path
                    logger.info(f"Genome index written to {path}")
    if fai is not None:
        genome = IndexedGenome(fasta, fai)
    else:
        logger.warning(f"Could not index {fasta} with samtools faidx; reading the whole genome into memory.")
        genome = dict((r.name, r) for r in SeqIO.parse(open(fasta), 'fasta'))
    return genome


# Version of the layout of the reference cache files; change it whenever what is stored changes
REF_CACHE_FORMAT = 2
# Suffix of the reference cache files, written next to the reference GTF (or in the output folder)
REF_CACHE_SUFFIX = '.sqanti3_cache'


def reference_cache_key(annot, gene_name, isoAnnot):
    """
    What a reference cache must have been made from to be used: the same GTF file (path, size
    and modification time), the same gtfToGenePred options and the same cache layout.
    """
    stat = os.stat(annot)
    return {'format': REF_CACHE_FORMAT, 'gtf': os.path.realpath(annot), 'size': stat.st_size,
            'mtime_ns': stat.st_mtime_ns, 'gene_name_as_name2': bool(gene_name or isoAnnot)}


def reference_cache_paths(annot, out_dir):
    """Places of the reference cache, by preference: next to the GTF, then in out_dir."""
    return [annot + REF_CACHE_SUFFIX,
            os.path.join(out_dir, os.path.basename(annot) + REF_CACHE_SUFFIX)]


def find_reference_cache(annot, out_dir, gene_name=False, isoAnnot=False):
    """
    Path of a reference cache that was made from this GTF with these options, or None.
    Only the key at the start of each file is read.

    Security note: the cache is a pickle, so it must not come from an untrusted source; a
    pickle written by someone else can run code when it is loaded.
    """
    key = reference_cache_key(annot, gene_name, isoAnnot)
    found = None
    for path in reference_cache_paths(annot, out_dir):
        if found is None and os.path.exists(path):
            try:
                with open(path, 'rb') as handle:
                    if pickle.load(handle) == key:
                        found = path
            except (OSError, EOFError, pickle.UnpicklingError, AttributeError, ImportError):
                pass
    return found


def load_reference_cache(annot, out_dir, gene_name, isoAnnot, logger=qc_logger):
    """
    Read the genePred text and the parsed genePred records of the reference from its cache.

    :return: (genePred text, list of genePredRecord in file order), or None without a valid cache
    """
    path = find_reference_cache(annot, out_dir, gene_name, isoAnnot)
    cached = None
    if path is not None:
        try:
            with open(path, 'rb') as handle:
                pickle.load(handle)
                cached = pickle.load(handle)
            logger.info(f"Reference annotation read from its cache {path}")
        except (OSError, EOFError, pickle.UnpicklingError, AttributeError, ImportError) as error:
            logger.warning(f"Could not read the reference cache {path} ({error}); parsing the GTF.")
    return cached


def save_reference_cache(annot, out_dir, gene_name, isoAnnot, genepred, references, logger=qc_logger):
    """
    Write the reference cache next to the GTF, or in out_dir when the GTF folder cannot be
    written. The file is written under a temporary name and then renamed, so a run reading
    the cache never sees half a file.
    """
    with open(genepred) as handle:
        genepred_text = handle.read()
    key = reference_cache_key(annot, gene_name, isoAnnot)
    saved = None
    for path in reference_cache_paths(annot, out_dir):
        if saved is None:
            temporary = None
            try:
                with tempfile.NamedTemporaryFile('wb', dir=os.path.dirname(os.path.abspath(path)),
                                                 prefix='.sqanti3_cache_', delete=False) as handle:
                    temporary = handle.name
                    pickle.dump(key, handle, protocol=pickle.HIGHEST_PROTOCOL)
                    pickle.dump((genepred_text, references), handle, protocol=pickle.HIGHEST_PROTOCOL)
                os.replace(temporary, path)
                saved = path
            except OSError as error:
                logger.warning(f"Could not write the reference cache {path}: {error}")
                if temporary is not None and os.path.exists(temporary):
                    os.remove(temporary)
    if saved is not None:
        logger.info(f"Reference annotation cached in {saved} for later runs")


def reference_parser(annot,out_dir,out_pref,genome_chroms,gene_name=False,isoAnnot=False,logger=qc_logger):
    """
    Parses the reference GTF file and generates various genomic interval data structures.

    Args:
        out_dir (str): Output directory where the reference annotation file will be saved.
        out_pref (str): Prefix for the output reference annotation file.
        gene_name (bool): Flag indicating whether to use gene names.
        isoAnnot (bool): Flag indicating whether to use isoform annotations.
        annot (str): Path to the input annotation GTF file.
        genome_chroms (list): List of chromosome names from the genome fasta, used for sanity checking.

    Returns:
        tuple: A tuple containing:
        - refs_1exon_by_chr (dict): Dictionary of single exon references by chromosome.
        - refs_exons_by_chr (dict): Dictionary of multi-exon references by chromosome.
        - junctions_by_chr (dict): Dictionary of junctions by chromosome.
        - junctions_by_gene (dict): Dictionary of junctions by gene.
        - known_5_3_by_gene (dict): Dictionary of known 5' and 3' ends by gene. 
    """
    from src.commands import GTF2GENEPRED_PROG

    referenceFiles = os.path.join(out_dir, "refAnnotation_"+out_pref+".genePred")
    logger.info("**** Parsing Reference Transcriptome....")
    cached = load_reference_cache(annot, out_dir, gene_name, isoAnnot, logger)
    if cached is not None:
        genepred_text, references = cached
        # The genePred is still written, as it is an output of the run
        if not os.path.exists(referenceFiles):
            with open(referenceFiles, 'w') as handle:
                handle.write(genepred_text)
    elif os.path.exists(referenceFiles):
        logger.info(f"{referenceFiles} already exists. Using it.")
        references = list(genePredReader(referenceFiles))
    else:
        # gtf to genePred
        cmd = f"{GTF2GENEPRED_PROG} {annot} {referenceFiles} -genePredExt -allErrors -ignoreGroupsWithoutExons"
        if gene_name or isoAnnot: #TODO: Discover why this flag was here or isoAnnot:
            if isoAnnot:
                qc_logger.warning("IsoAnnotLite needs the reference annotation to have the value 'gene_name' in the attributes column")
                qc_logger.warning("If the QC report has no genes, double check your reference GTF.")
            cmd += ' -geneNameAsName2'
        run_command(cmd,logger, f"{out_dir}/logs/GTF_to_genePred.log", "GTF to genePred conversion")
        references = list(genePredReader(referenceFiles))
        # Only a genePred converted here from this GTF is cached: one found in out_dir
        # may come from another annotation
        save_reference_cache(annot, out_dir, gene_name, isoAnnot, referenceFiles, references, logger)

    ## parse reference annotation
    # 1. ignore all miRNAs (< 200 bp)
    # 2. separately store single exon and multi-exon references
    refs_1exon_by_chr = defaultdict(lambda: IntervalTree()) #IntervalTree is used to efficiently hangle genomic intervals
    refs_exons_by_chr = defaultdict(lambda: IntervalTree())
    # store donors as the exon end (1-based) and acceptor as the exon start (0-based)
    # will convert the sets to sorted list later
    junctions_by_chr = defaultdict(lambda: {'donors': set(), 
                                            'acceptors': set(),
                                            'da_pairs': {'+': set(), '-': set()}})
    # dict of gene name --> set of junctions (don't need to record chromosome)
    junctions_by_gene = defaultdict(lambda: set())
    # dict of gene name --> list of known begins and ends (begin always < end, regardless of strand)
    known_5_3_by_gene = defaultdict(lambda: {'begin':set(), 'end': set()})

    for r in references:
        known_5_3_by_gene[r.gene]['begin'].add(r.txStart)
        known_5_3_by_gene[r.gene]['end'].add(r.txEnd)
        if r.exonCount == 1:
            refs_1exon_by_chr[r.chrom].insert(r.txStart, r.txEnd, r)
        else:
            refs_exons_by_chr[r.chrom].insert(r.txStart, r.txEnd, r)
            # only store junctions for multi-exon transcripts
            for d, a in r.junctions:
                junctions_by_chr[r.chrom]['donors'].add(d)
                junctions_by_chr[r.chrom]['acceptors'].add(a)
                junctions_by_chr[r.chrom]['da_pairs'][r.strand].add((d,a))
                junctions_by_gene[r.gene].add((d,a))

    # check that all genes' chromosomes are in the genome file
    ref_chroms = set(refs_1exon_by_chr.keys()).union(list(refs_exons_by_chr.keys()))
    diff = ref_chroms.difference(genome_chroms)
    if len(diff) > 0:
        logger.warning(f"Reference annotation contains chromosomes not in genome: {','.join(diff)}\n")

    # convert the content of junctions_by_chr to sorted list
    # This uses dictionary to iterate over the chromosomes, keeping the keys, but sorting the values
    junctions_by_chr = {
        k: {
            key: sorted(list(value)) if key != 'da_pairs' else {
                strand: sorted(list(pairs)) for strand, pairs in value.items()
            }
            for key, value in v.items()
        }
        for k, v in junctions_by_chr.items()
    }
    
    # TODO: Find a more efficient way to fix this
    for chr in junctions_by_chr.keys():
        junctions_by_chr[chr]['da_tree'] = IntervalTree()
        for strand in junctions_by_chr[chr]['da_pairs'].keys():
            for junction in junctions_by_chr[chr]['da_pairs'][strand]:
                junctions_by_chr[chr]['da_tree'].insert(junction[0], junction[1], (*junction,strand))
    return dict(refs_1exon_by_chr), dict(refs_exons_by_chr), dict(junctions_by_chr), dict(junctions_by_gene), dict(known_5_3_by_gene)


def isoforms_parser(queryFile):
    """
    Parse input isoforms (GTF) to dict (chr --> sorted list)
    """
    qc_logger.info("**** Parsing Isoforms.")
    isoforms_list = defaultdict(lambda: []) # chr --> list to be sorted later

    for r in genePredReader(queryFile):
        isoforms_list[r.chrom].append(r)

    for k in isoforms_list:
        isoforms_list[k].sort(key=lambda r: r.txStart)

    return isoforms_list


def STARcov_parser(coverageFiles): # just valid with unstrand-specific RNA-seq protocols.
    """
    :param coverageFiles: comma-separated list of STAR junction output files or a directory containing junction files
    :return: list of samples, dict of (chrom,strand) --> (0-based start, 1-based end) --> {dict of sample -> (uniq,multi) reads supporting this junction}
    """
    if os.path.isdir(coverageFiles):
        cov_files = glob.glob(coverageFiles + "/*SJ.out.tab")
    elif coverageFiles.count(',') > 0: # In case the files are as a whole string and not a list
        cov_files = coverageFiles.split(",")
    else:
        cov_files = glob.glob(coverageFiles)

    qc_logger.info(f"Input pattern: {coverageFiles}.\nThe following files found and to be read as junctions:\n" + '\n'.join(cov_files))

    cov_by_chrom_strand = defaultdict(lambda: defaultdict(lambda: defaultdict(lambda: (0,0))))
    undefined_strand_count = 0
    all_read = 0
    samples = []
    for file in cov_files:
        prefix = os.path.basename(file[:file.rfind('.')]) # use this as sample name
        samples.append(prefix)
        for r in STARJunctionReader(file):
            if r.strand == 'NA':
                # undefined strand, so we put them in BOTH strands otherwise we'll lose all non-canonical junctions from STAR
                cov_by_chrom_strand[(r.chrom, '+')][(r.start, r.end)][prefix] = (r.unique_count, r.multi_count)
                cov_by_chrom_strand[(r.chrom, '-')][(r.start, r.end)][prefix] = (r.unique_count, r.multi_count)
                undefined_strand_count += 1
            else:
                cov_by_chrom_strand[(r.chrom, r.strand)][(r.start, r.end)][prefix] = (r.unique_count, r.multi_count)
            all_read += 1
    qc_logger.info(f"{all_read} junctions read. {undefined_strand_count} junctions added to both strands because no strand information from STAR.")

    return samples, cov_by_chrom_strand


def expression_parser(expressionFile):
    """
    Currently accepts expression format: Kallisto or RSEM
    It need the functions mergeDict, flatten to be defined before it
    :param expressionFile: Kallisto or RSEM
    :return: dict of PBID --> TPM
    Include the possibility of providing an expression matrix --> first column must be "ID"
    """
    # Similar to the STARcov_parser, the expression file can be a directory or a list of files
    if os.path.isdir(expressionFile)==True:
                exp_paths = [os.path.join(expressionFile,fn) for fn in next(os.walk(expressionFile))[2]]
    else:
                exp_paths = expressionFile.split(",")
    exp_all = {}
    ismatrix = False
    for exp_file in exp_paths:
        reader = csv.DictReader(open(exp_file), delimiter='\t')
        # Finds the file format based on the header
        if all(k in reader.fieldnames for k in EXP_KALLISTO_HEADERS):
                qc_logger.info("Detected Kallisto expression format. Using 'target_id' and 'tpm' field.")
                name_id, name_tpm = 'target_id', 'tpm'
        elif all(k in reader.fieldnames for k in EXP_RSEM_HEADERS):
                qc_logger.info("Detected RSEM expression format. Using 'transcript_id' and 'TPM' field.")
                name_id, name_tpm = 'transcript_id', 'TPM'
        elif reader.fieldnames[0]=="ID":
                qc_logger.info("Detected expression matrix format")
                ismatrix = True
                name_id = 'ID'
        else:
                qc_logger.error(f"Expected Kallisto or RSEM file format from {expressionFile}. Abort!")
                sys.exit(1)
        exp_sample = {}
        if ismatrix:
            for r in reader:
                exp_sample[r[name_id]] = np.average(list(map(float,list(r.values())[1:])))
        else:
            for r in reader:
                exp_sample[r[name_id]] = float(r[name_tpm])

        exp_all = mergeDict(exp_all, exp_sample)

    exp_dict = {}
    if len(exp_paths)>1:
        for k in exp_all:
            exp_all[k] = list(flatten(exp_all[k]))
            exp_dict[k] = mean(exp_all[k])
        return exp_dict
    else:
        exp_dict=exp_all
        return exp_dict


def get_fusion_component(fusion_gtf):
    """
    Parses a GTF file containing fusion gene information and calculates the 
    cumulative exon lengths for each isoform of each gene.

    Args:
        fusion_gtf (str): Path to the GTF file containing fusion gene data.

    Returns:
        dict: A dictionary where keys are fusion gene identifiers in the format 
              "PBfusion.<gene>.<isoform>" and values are tuples containing:
              - The cumulative number of exons up to and including the current isoform.
              - The cumulative length of exons up to and including the current isoform.
    """
    components = defaultdict(lambda: {})
    for r in collapseGFFReader(fusion_gtf):
        # Fix negative strand coordinates
        if r.strand == '-': 
            r.start, r.end =  r.ref_exons[-1].start, r.ref_exons[0].end # Positions get shifted by 1
            r.ref_exons.reverse() # Fix the reference exons 
        m = seqid_fusion.match(r.seqid)
        gene, iso = int(m.group(1)), int(m.group(2))
        components[gene][iso] = sum(e.end-e.start for e in r.ref_exons)

    result = {}
    for gene, comp in components.items():
        comp = list(comp.items())
        comp.sort(key=lambda x: x[0])  # now comp is (<isoform indx>, <length>)
        _iso, _len = comp[0]
        _acc = _len
        result[f"PBfusion.{gene}.{_iso}"] = (1, _len)
        for _iso, _len in comp[1:]:
            result[f"PBfusion.{gene}.{_iso}"] = (_acc+1, _acc+_len)
            _acc += _len
    return result


    """Helper to convert strings to numbers, handling NA or missing values as 0"""
    if value == 'NA':
        return 0
    try:
        return int(value)
    except ValueError:
        try:
            return float(value)
        except ValueError:
            return 0
        
        
def count_file_sep(count_file):
    """Delimiter of a count file (TSV or CSV), sniffed after the leading '#' comment lines."""
    with open(count_file, 'r') as f:
        # Skip comments to find header
        pos = f.tell()
        line = f.readline()
        while line and line.startswith('#'):
            pos = f.tell()
            line = f.readline()

        # Sniff
        f.seek(pos)
        chunk = f.read(2048)
        try:
            return csv.Sniffer().sniff(chunk).delimiter
        except csv.Error:
            return '\t' if '\t' in line else ','

def count_file_samples(count_file):
    """Sample names of a count file, read from its header only (every column but the first).
    Used to check the counts design before the long steps of QC and rescue run."""
    header = pd.read_csv(count_file, sep=count_file_sep(count_file), comment='#', nrows=0)
    return header.columns[1:].tolist()

def parse_counts(count_file):
    """
    Parses a count file into a Pandas DataFrame.
    Optimized for multi-sample requantification pipelines.

    Features:
    - Auto-detects delimiter (CSV/TSV).
    - Preserves all sample columns dynamically.
    - Handles 'NA' by converting to 0.
    - Preserves fractional counts as provided.
    - Returns a dense matrix ready for groupby operations.
    """
    try:
        # 1. Sniff the delimiter
        sep = count_file_sep(count_file)

        # 2. Read with Pandas
        # dtype={'isoform': str} ensures IDs like "001" aren't read as integer 1
        df = pd.read_csv(count_file, sep=sep, dtype={0: str}, comment='#')

        # 3. Dynamic Column Validation
        # Rename first column to standard 'isoform' for easier merging later
        df.rename(columns={df.columns[0]: 'isoform'}, inplace=True)

        if df.shape[1] < 2:
            qc_logger.error(f"File {count_file} has no sample columns.")
            sys.exit(1)

        # 4. Handle NAs and validate dtypes
        # Counts are kept as provided. EM-based quantifiers (bambu, salmon,
        # kallisto, RSEM) report fractional abundances; truncating them biases
        # expression downward and collapses low-expression transcripts to zero.
        sample_cols = df.columns[1:]

        # Empty files have no values to infer a numeric dtype from, so pandas
        # types their columns as object. Skip the check rather than reject them.
        if len(df) > 0:
            non_numeric = [c for c in sample_cols
                           if not pd.api.types.is_numeric_dtype(df[c])]
            if non_numeric:
                qc_logger.error(f"Non-numeric count columns in {count_file}: {non_numeric}")
                sys.exit(1)

        df[sample_cols] = df[sample_cols].fillna(0)

        if len(df) > 0 and (df[sample_cols] % 1 != 0).any().any():
            qc_logger.info("Fractional counts detected in FL count file; values preserved as provided.")

        return df

    except Exception as e:
        qc_logger.error(f"Error parsing count file {count_file}: {e}")
        sys.exit(1)

# Group names become prevalence_<group> columns and keys of the rules JSON file
VALID_GROUP_NAME = re.compile(r"^[A-Za-z0-9_.]+$")
# Columns of the counts design file: sample name and its experimental group
DESIGN_COLUMNS = ["sample", "group"]

def read_counts_design(design_file, logger=qc_logger):
    """Read the experimental design: which samples belong to each group.

    The file is a TSV or CSV table with a header and one row per sample: the
    "sample" column holds the sample names, as in the header of the --fl_count
    file, and the "group" column the experimental group of each sample. Any
    other column is ignored.

        sample  group
        K1      K
        K2      K
        B1      B

    Args:
        design_file (str): path to the TSV/CSV design file
        logger: logger of the calling module (qc_logger or rescue_logger)

    Returns:
        dict: group name -> list of sample names, in file order

    Exits:
        Calls sys.exit(1) if the file cannot be parsed, lacks the sample or
        group columns, has empty values, uses a group name that is not a valid
        column suffix, or assigns a sample more than once.
    """
    with open(design_file, 'r') as f:
        header = f.readline()
    sep = '\t' if '\t' in header else ','
    try:
        df = pd.read_csv(design_file, sep=sep, dtype=str)
    except (pd.errors.EmptyDataError, pd.errors.ParserError) as e:
        logger.error(f"Error parsing counts design file {design_file}: {e}")
        sys.exit(1)

    df.columns = df.columns.str.strip()
    if df.empty or not all(c in df.columns for c in DESIGN_COLUMNS):
        logger.error("The counts design file must be a TSV/CSV table with a header and the "
                     "columns 'sample' and 'group', with one row per sample.")
        sys.exit(1)

    df = df[DESIGN_COLUMNS].apply(lambda col: col.str.strip())
    if df.isna().any().any() or (df == "").any().any():
        logger.error("Empty sample or group names in the counts design file.")
        sys.exit(1)

    invalid = sorted({g for g in df["group"] if not VALID_GROUP_NAME.match(g)})
    if invalid:
        logger.error(f"Invalid group names in the counts design file: {invalid}. Use only "
                     "letters, digits, '_' and '.' (they become the columns prevalence_<group>).")
        sys.exit(1)

    duplicated = sorted(df.loc[df["sample"].duplicated(), "sample"].unique())
    if duplicated:
        logger.error(f"Samples assigned more than once in the counts design file: {duplicated}")
        sys.exit(1)

    design = df.groupby("group", sort=False)["sample"].apply(list).to_dict()
    return design

def check_counts_design(design, fl_samples, logger=qc_logger):
    """Check the design against the samples of the count file (--fl_count in QC, --counts in rescue).

    Every sample of the design must be in the count file. Samples of the count
    file left out of the design are allowed: they may be samples that should not
    take part in any group (for instance, mixtures used as a response variable).
    With a single-sample count file, prevalence can only be 0 or 1, so the
    design is ignored with a warning.

    Args:
        design (dict): group name -> list of sample names (read_counts_design)
        fl_samples (list): sample names of the count file
        logger: logger of the calling module (qc_logger or rescue_logger)

    Returns:
        dict: the design, or an empty dict if the count file is single-sample

    Exits:
        Calls sys.exit(1) if a sample of the design is not in the count file.
    """
    if len(fl_samples) < 2:
        logger.warning("The count file has a single sample, so prevalence can only be 0 or 1: "
                       "--counts_design is ignored and there are no prevalence_<group> columns.")
        design = {}

    in_design = [s for samples in design.values() for s in samples]
    missing = [s for s in in_design if s not in fl_samples]
    if missing:
        logger.error(f"Samples in the counts design file not found in the count file: {missing}")
        logger.error(f"Available samples: {fl_samples}")
        sys.exit(1)

    unused = [s for s in fl_samples if s not in in_design]
    if design and unused:
        logger.warning(f"Samples not assigned to any group in the counts design file: {unused}")

    for group, samples in design.items():
        if len(samples) == 1:
            logger.warning(f"Group {group!r} has a single sample: its prevalence can only be 0 or 1.")

    return design

def parse_td2_to_dict(td2_faa):
    """
    Parses the TD2 FASTA file to extract cds information.

    Returns:
        cdsDict (dict): Keys are CDS IDs, values are myQueryProteins objects.
        records (list): List of dicts with keys: record, id_pre, protein_length, cds_start, cds_end
    """
    cdsDict = {}
    records = []

    for r in SeqIO.parse(open(td2_faa), 'fasta'):
        info = extract_variables(r.description)
        id_pre = info['id_pre']
        try:
            cdsDict[id_pre] = myQueryProteins(
                info['cds_start'],
                info['cds_end'],
                info['protein_length'],
                protein_seq = str(r.seq),
                proteinID=id_pre,
                psauron_score=info['psauron_score'],
                cds_type=info['cds_type']
            )
        except TypeError as e:
            qc_logger.error(f"Error parsing record {r.id}: {e}")
            qc_logger.error(info['cds_type'],type(info['cds_type']))
            sys.exit(1)
        # Include the record object along with extracted info
        records.append({
            'record': r,
            **info
        })

    return cdsDict, records

def write_corr_cds(corrORF, records):
    """
    Writes reformatted CDS information to a file.
    """
    with open(corrORF, "w") as f:
        for entry in records:
            r = entry['record']
            newid = f"{entry['id_pre']}\t{r.id}|{entry['protein_length']}_aa|{entry['psauron_score']}|{entry['cds_type']}|{entry['cds_start']}|{entry['cds_end']}"
            f.write(f">{newid}\n{str(r.seq)}\n")

def parse_corrORF(corrORF):
    orfDict = {}
    for r in SeqIO.parse(open(corrORF), 'fasta'):
        # now process ORFs into myQueryProtein objects
        pattern = re.compile(r'^.*\|(?P<prot_len>\d+)_aa\|(?P<psauron_score>\S+)\|(?P<cds_type>\S+)\|(?P<start>\d+)\|(?P<end>\d+)$')
        m = pattern.match(r.description)
        if m is None:
            qc_logger.error(f"Expected the CDS IDs to be of format '<protein_id> cds_name|<size>_aa|<psauron_score>|<orf_type>|<cds_start>|<cds_end>' but instead saw: {r.description} Abort!")
            sys.exit(1)
        orfDict[r.id] = myQueryProteins(
            int(m.group('start')),
            int(m.group('end')),
            int(m.group('prot_len')),
            protein_seq=str(r.seq),
            proteinID=r.id,
            psauron_score=float(m.group('psauron_score')),
            cds_type=m.group('cds_type')
        )
    return orfDict

def parse_TD2(corrORF, td2_faa):
    """
    Parses the TD2 output and writes corrected FASTA entries to a file.

    Returns:
        cdsDict (dict): Dictionary with CDS metadata.
    """
    cdsDict, records = parse_td2_to_dict(td2_faa)
    write_corr_cds(corrORF, records)
    return cdsDict

def extract_variables(s):
    # Extract the ID prefix and CDS coordinates with strand
    match = re.search(r'ORF type:(?P<cds_type>[^\s:]+)\ .*?psauron_score=(?P<psauron_score>[0-9.]+).*?len:(?P<protein_length>\d+).*?(?P<id>\S+):(?P<start>\d+)-(?P<end>\d+)\([+-]\)', s)
    if not match:
        qc_logger.error(f"Failed to parse information from: {s}")
        sys.exit(1)
    return {
        'id_pre': match.group('id'),
        'cds_start': int(match.group('start')),
        'cds_end': int(match.group('end')),
        'protein_length': int(match.group('protein_length')),
        'psauron_score': float(match.group('psauron_score')),
        'cds_type': match.group('cds_type')
    }

