import os
import sys
import glob
import io
import itertools
import mmap
import pickle
import re
import csv
import shutil
import struct
import subprocess
import tempfile

from array import array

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
from src.qc_classes import genePredReader, genePredRecord, myQueryProteins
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
REF_CACHE_FORMAT = 3
# Suffix of the reference cache files, written next to the reference GTF (or in the output folder)
REF_CACHE_SUFFIX = '.sqanti3_cache'
# Last bytes of a reference cache: the offset of its index, a little-endian 64-bit integer
REF_CACHE_TRAILER = struct.Struct('<q')
# Largest read asked of os.pread at once (1 GiB)
PREAD_MAX_BYTES = 1 << 30
# Size of the pieces in which the genePred is copied out of the cache (8 MiB)
COPY_PIECE_BYTES = 8 << 20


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


def read_exactly(fd: int, length: int, offset: int) -> bytes:
    """
    Read length bytes of an open file from offset with os.pread, which does not move the
    file offset: processes forked after the file was opened can read it at the same time.

    :param fd: file descriptor
    :param length: number of bytes to read
    :param offset: position of the first byte
    :return: the bytes read
    :raises EOFError: if the file ends before length bytes
    """
    pieces = []
    remaining = length
    position = offset
    piece = b'start'
    while remaining > 0 and piece:
        piece = os.pread(fd, min(remaining, PREAD_MAX_BYTES), position)
        pieces.append(piece)
        remaining -= len(piece)
        position += len(piece)
    if remaining > 0:
        raise EOFError(f"File ended {remaining} bytes before the expected end")
    result = b''.join(pieces)

    return result


def build_reference_dicts(references: list) -> tuple[dict, dict, dict, dict, dict]:
    """
    Build the structures used to classify the queries from reference genePred records.

    :param references: genePredRecord objects of the reference, in file order
    :return: refs_1exon_by_chr and refs_exons_by_chr (chromosome -> IntervalTree of
             single-exon and multi-exon references), junctions_by_chr (chromosome -> donors,
             acceptors, donor-acceptor pairs by strand and their IntervalTree),
             junctions_by_gene (gene -> set of junctions) and known_5_3_by_gene
             (gene -> sets of known transcript begins and ends)
    """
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
    result = (dict(refs_1exon_by_chr), dict(refs_exons_by_chr), dict(junctions_by_chr),
              dict(junctions_by_gene), dict(known_5_3_by_gene))

    return result


def reference_sections(references: list) -> dict[str, tuple[list, dict, dict]]:
    """
    Split the reference records by chromosome for the reference cache.

    Each gene keeps its junctions and transcript ends over the whole annotation, as lists in
    the order in which build_reference_dicts first adds them to its sets: adding them again in
    that order makes sets that iterate in the same order, so a chromosome classified from its
    section gives the same result as with the whole annotation.

    :param references: genePredRecord objects of the reference, in file order
    :return: chromosome -> (its records in file order, gene -> junction list for the genes with
             a multi-exon reference, gene -> (begin list, end list)), chromosomes in order of
             first appearance
    """
    records_by_chrom = {}
    gene_junctions = {}
    gene_begins = {}
    gene_ends = {}
    # Dicts with None values keep the first-insertion order of a set
    for r in references:
        records_by_chrom.setdefault(r.chrom, []).append(r)
        gene_begins.setdefault(r.gene, {})[r.txStart] = None
        gene_ends.setdefault(r.gene, {})[r.txEnd] = None
        if r.exonCount != 1:
            for d, a in r.junctions:
                gene_junctions.setdefault(r.gene, {})[(d, a)] = None
    result = {}
    for chrom, records in records_by_chrom.items():
        genes = dict.fromkeys(r.gene for r in records)
        result[chrom] = (records,
                         {gene: list(gene_junctions[gene]) for gene in genes if gene in gene_junctions},
                         {gene: (list(gene_begins[gene]), list(gene_ends[gene])) for gene in genes})

    return result


def chromosome_reference(chrom: str, section: tuple[list, dict, dict]) -> tuple[dict, dict, dict, dict, dict]:
    """
    The structures of build_reference_dicts for one chromosome, from its cache section.

    :param chrom: chromosome name
    :param section: (records, gene junctions, gene ends) made by reference_sections
    :return: the five dicts of build_reference_dicts with only this chromosome and its genes;
             the gene sets hold the genes' junctions and ends over the whole annotation
    """
    records, gene_junctions, gene_ends = section
    refs_1exon_by_chr, refs_exons_by_chr, junctions_by_chr, _, _ = build_reference_dicts(records)
    # Sets filled one element at a time in the stored order, as build_reference_dicts does
    junctions_by_gene = {}
    for gene, junctions in gene_junctions.items():
        junctions_by_gene[gene] = set()
        for junction in junctions:
            junctions_by_gene[gene].add(junction)
    known_5_3_by_gene = {}
    for gene, (begins, ends) in gene_ends.items():
        known_5_3_by_gene[gene] = {'begin': set(), 'end': set()}
        for begin in begins:
            known_5_3_by_gene[gene]['begin'].add(begin)
        for end in ends:
            known_5_3_by_gene[gene]['end'].add(end)
    result = (refs_1exon_by_chr, refs_exons_by_chr, junctions_by_chr, junctions_by_gene,
              known_5_3_by_gene)

    return result


class CachedReference(object):
    """
    Reference annotation read from its cache one chromosome at a time.

    After its key, the cache holds the genePred text of the reference, one pickled section per
    chromosome (see reference_sections), an index of where they are and, in its last 8 bytes,
    the offset of that index. The file is opened when the object is made and read with
    os.pread: forked workers share the descriptor without sharing a file offset, and the file
    can be removed afterwards (a cache written in a temporary folder).
    """
    def __init__(self, path: str) -> None:
        """
        :param path: reference cache file
        :raises OSError, EOFError, pickle.UnpicklingError, struct.error: if it cannot be read
        """
        self.path = path
        self.fd = os.open(path, os.O_RDONLY)
        size = os.fstat(self.fd).st_size
        trailer = read_exactly(self.fd, REF_CACHE_TRAILER.size, size - REF_CACHE_TRAILER.size)
        index_offset = REF_CACHE_TRAILER.unpack(trailer)[0]
        self.index = pickle.loads(read_exactly(self.fd, size - REF_CACHE_TRAILER.size - index_offset,
                                               index_offset))

    @property
    def chromosomes(self) -> list[str]:
        """Chromosomes with reference transcripts, in order of first appearance."""
        result = list(self.index['chromosomes'])

        return result

    def write_genepred(self, path: str) -> None:
        """
        Write the genePred of the reference, 8 MiB at a time.

        :param path: output genePred file
        """
        offset, length = self.index['genepred']
        with open(path, 'wb') as handle:
            for start in range(offset, offset + length, COPY_PIECE_BYTES):
                handle.write(read_exactly(self.fd, min(COPY_PIECE_BYTES, offset + length - start), start))

    def records(self) -> list:
        """
        All the reference records in file order, read from the genePred text as genePredReader
        reads a file (up to its first empty line).

        :return: list of genePredRecord
        """
        offset, length = self.index['genepred']
        text = io.StringIO(read_exactly(self.fd, length, offset).decode(), newline=None)
        result = [genePredRecord.from_line(line)
                  for line in itertools.takewhile(lambda line: line.strip(), text)]

        return result

    def load(self, chrom: str) -> tuple[dict, dict, dict, dict, dict]:
        """
        The reference structures of one chromosome (see chromosome_reference).

        :param chrom: chromosome name
        :return: the five dicts, empty for a chromosome without reference transcripts
        """
        result = ({}, {}, {}, {}, {})
        if chrom in self.index['chromosomes']:
            offset, length = self.index['chromosomes'][chrom]
            result = chromosome_reference(chrom, pickle.loads(read_exactly(self.fd, length, offset)))

        return result


class InMemoryReference(object):
    """
    Reference annotation parsed in memory, handed out by chromosome like CachedReference.
    Used when no cache could be written.
    """
    def __init__(self, references: list) -> None:
        """
        :param references: genePredRecord objects of the reference, in file order
        """
        self.dicts = build_reference_dicts(references)
        self.genes_by_chrom = {}
        for r in references:
            self.genes_by_chrom.setdefault(r.chrom, {})[r.gene] = None

    @property
    def chromosomes(self) -> list[str]:
        """Chromosomes with reference transcripts, in order of first appearance."""
        result = list(self.genes_by_chrom)

        return result

    def load(self, chrom: str) -> tuple[dict, dict, dict, dict, dict]:
        """
        The reference structures of one chromosome: the same objects as for the whole
        annotation, restricted to this chromosome and its genes.

        :param chrom: chromosome name
        :return: the five dicts, empty for a chromosome without reference transcripts
        """
        refs_1exon_by_chr, refs_exons_by_chr, junctions_by_chr, junctions_by_gene, \
            known_5_3_by_gene = self.dicts
        genes = self.genes_by_chrom.get(chrom, {})
        result = ({chrom: refs_1exon_by_chr[chrom]} if chrom in refs_1exon_by_chr else {},
                  {chrom: refs_exons_by_chr[chrom]} if chrom in refs_exons_by_chr else {},
                  {chrom: junctions_by_chr[chrom]} if chrom in junctions_by_chr else {},
                  {gene: junctions_by_gene[gene] for gene in genes if gene in junctions_by_gene},
                  {gene: known_5_3_by_gene[gene] for gene in genes})

        return result


def load_reference_cache(annot, out_dir, gene_name, isoAnnot, logger=qc_logger):
    """
    Open the reference cache made from this GTF with these options.

    :return: CachedReference, or None without a valid cache
    """
    path = find_reference_cache(annot, out_dir, gene_name, isoAnnot)
    cached = None
    if path is not None:
        try:
            cached = CachedReference(path)
            logger.info(f"Reference annotation read from its cache {path}")
        except (OSError, EOFError, pickle.UnpicklingError, AttributeError, ImportError,
                struct.error) as error:
            logger.warning(f"Could not read the reference cache {path} ({error}); parsing the GTF.")
    return cached


def write_reference_cache(handle, key: dict, genepred: str, references: list) -> None:
    """
    Write a reference cache (layout in CachedReference) to an open binary file.

    :param handle: binary file open for writing, at its start
    :param key: reference_cache_key of the GTF
    :param genepred: genePred file converted from the GTF
    :param references: its genePredRecord objects, in file order
    """
    pickle.dump(key, handle, protocol=pickle.HIGHEST_PROTOCOL)
    index = {'chromosomes': {}}
    start = handle.tell()
    with open(genepred, 'rb') as text:
        shutil.copyfileobj(text, handle)
    index['genepred'] = (start, handle.tell() - start)
    for chrom, section in reference_sections(references).items():
        start = handle.tell()
        pickle.dump(section, handle, protocol=pickle.HIGHEST_PROTOCOL)
        index['chromosomes'][chrom] = (start, handle.tell() - start)
    index_offset = handle.tell()
    pickle.dump(index, handle, protocol=pickle.HIGHEST_PROTOCOL)
    handle.write(REF_CACHE_TRAILER.pack(index_offset))


def save_reference_cache(annot, out_dir, gene_name, isoAnnot, genepred, references, logger=qc_logger):
    """
    Write the reference cache next to the GTF, or in out_dir when the GTF folder cannot be
    written. The file is written under a temporary name and then renamed, so a run reading
    the cache never sees half a file.

    :return: path of the cache written, or None
    """
    key = reference_cache_key(annot, gene_name, isoAnnot)
    saved = None
    for path in reference_cache_paths(annot, out_dir):
        if saved is None:
            temporary = None
            try:
                with tempfile.NamedTemporaryFile('wb', dir=os.path.dirname(os.path.abspath(path)),
                                                 prefix='.sqanti3_cache_', delete=False) as handle:
                    temporary = handle.name
                    write_reference_cache(handle, key, genepred, references)
                os.replace(temporary, path)
                saved = path
            except OSError as error:
                logger.warning(f"Could not write the reference cache {path}: {error}")
                if temporary is not None and os.path.exists(temporary):
                    os.remove(temporary)
    if saved is not None:
        logger.info(f"Reference annotation cached in {saved} for later runs")
    return saved


def convert_reference(annot, out_dir, referenceFiles, gene_name, isoAnnot, logger=qc_logger):
    """
    Read the reference records from the genePred already in out_dir, or convert the GTF to
    genePred and cache the result.

    :return: (list of genePredRecord in file order, path of the cache written or None)
    """
    from src.commands import GTF2GENEPRED_PROG

    saved = None
    if os.path.exists(referenceFiles):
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
        saved = save_reference_cache(annot, out_dir, gene_name, isoAnnot, referenceFiles, references, logger)
    return references, saved


def warn_chromosomes_not_in_genome(ref_chroms, genome_chroms, logger=qc_logger):
    """Warn about reference chromosomes missing from the genome FASTA."""
    diff = set(ref_chroms).difference(genome_chroms)
    if len(diff) > 0:
        logger.warning(f"Reference annotation contains chromosomes not in genome: {','.join(diff)}\n")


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
    referenceFiles = os.path.join(out_dir, "refAnnotation_"+out_pref+".genePred")
    logger.info("**** Parsing Reference Transcriptome....")
    cached = load_reference_cache(annot, out_dir, gene_name, isoAnnot, logger)
    if cached is not None:
        # The genePred is still written, as it is an output of the run
        if not os.path.exists(referenceFiles):
            cached.write_genepred(referenceFiles)
        references = cached.records()
        os.close(cached.fd)
    else:
        references, _ = convert_reference(annot, out_dir, referenceFiles, gene_name, isoAnnot, logger)

    reference = build_reference_dicts(references)
    # check that all genes' chromosomes are in the genome file
    warn_chromosomes_not_in_genome(set(reference[0]).union(reference[1]), genome_chroms, logger)
    return reference


def reference_by_chromosome(annot, out_dir, out_pref, genome_chroms, gene_name=False, isoAnnot=False,
                            logger=qc_logger):
    """
    Parse the reference annotation as reference_parser does, but hand it out one chromosome
    at a time: from its cache when there is one (only the chromosome being classified is in
    memory), or from memory when no cache could be written.

    :return: CachedReference or InMemoryReference
    """
    referenceFiles = os.path.join(out_dir, "refAnnotation_"+out_pref+".genePred")
    logger.info("**** Parsing Reference Transcriptome....")
    reference = load_reference_cache(annot, out_dir, gene_name, isoAnnot, logger)
    if reference is not None:
        # The genePred is still written, as it is an output of the run
        if not os.path.exists(referenceFiles):
            reference.write_genepred(referenceFiles)
    else:
        references, saved = convert_reference(annot, out_dir, referenceFiles, gene_name, isoAnnot, logger)
        if saved is not None:
            try:
                reference = CachedReference(saved)
            except (OSError, EOFError, pickle.UnpicklingError, struct.error) as error:
                logger.warning(f"Could not read the reference cache {saved} ({error}); keeping the "
                               "reference in memory.")
        if reference is None:
            reference = InMemoryReference(references)

    # check that all genes' chromosomes are in the genome file
    warn_chromosomes_not_in_genome(reference.chromosomes, genome_chroms, logger)
    return reference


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


def genepred_chromosome_offsets(queryFile: str) -> dict[str, array]:
    """
    Where the records of each chromosome start in a genePred file, read as genePredReader
    reads it (up to the first empty line). Only the offsets are kept, so the records of one
    chromosome can be read at a time.

    :param queryFile: genePred file
    :return: chromosome -> byte offsets of its lines, chromosomes in order of first appearance
    """
    result = {}
    with open(queryFile, 'rb') as handle:
        position = handle.tell()
        line = handle.readline()
        while line.strip():
            chrom = line.strip().split(b'\t')[1].decode()
            if chrom not in result:
                result[chrom] = array('q')
            result[chrom].append(position)
            position = handle.tell()
            line = handle.readline()

    return result


def isoforms_of_chromosome(queryFile: str, offsets: array) -> list:
    """
    The records of one chromosome sorted by start, as isoforms_parser sorts them.

    :param queryFile: genePred file
    :param offsets: byte offsets of the chromosome lines (genepred_chromosome_offsets)
    :return: list of genePredRecord
    """
    result = []
    with open(queryFile, 'rb') as handle:
        for position in offsets:
            handle.seek(position)
            result.append(genePredRecord.from_line(handle.readline().decode()))
    result.sort(key=lambda r: r.txStart)

    return result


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

