#!/usr/bin/env python
__author__ = 'etseng@pacb.com'

"""
Convert a SAM file into GFF3 format (https://uswest.ensembl.org/info/website/upload/gff3.html)
 that also includes additional information that GMAP GFF3 for the 'mRNA' type:
   --- coverage
   --- identity
   --- matches
   --- mismatches
   --- indels


ex: from GMAP

6   cow_hereford    mRNA    109018744   109018861   .   +   .   \
     ID=myid.mrna1;Name=myid;Parent=myid.path1;coverage=29.5;identity=98.3;matches=116;mismatches=2;indels=0;unknowns=0

"""

#!/usr/bin/env python
import hashlib
import mmap
import os
import re
import shutil
import sys
from array import array
from collections import Counter
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor
from urllib.parse import quote

import numpy as np
from BCBio import GFF as BCBio_GFF
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from src.utilities.cupcake.io.BioReaders import GMAPSAMReader, transcript_strand

# IDs made only of these characters are written as they are. They are the
# characters that BCBio's GFF3 writer leaves unescaped (unreserved ones plus
# its safe set ":/ "), so the output stays identical to the BCBio one.
_SAFE_ID = re.compile(r"[A-Za-z0-9_.~:/ -]*")
# Reference length of a CIGAR block: M, D, = and X consume the reference.
_REF_LEN = re.compile(r"(\d+)[MDX=]")
# An N operation (intron) closes an exon and opens the next one.
_INTRON = re.compile(r"(\d+)N")
# CIGAR operations accepted by GMAPSAMRecord.parse_cigar.
_VALID_CIGAR = re.compile(r"(?:\d+[MIDNSHX=])+")
# Secondary (256) and supplementary (2048) alignments are skipped (issue #216).
_NON_PRIMARY = 256 | 2048
# Inputs smaller than this are converted in a single block: starting worker
# processes would cost more than it saves.
_MIN_PARALLEL_BYTES = 16 * 1024 * 1024
# Lines of the genePred whose order positions are converted to Python ints
# at a time when they are written in sorted order.
_GENEPRED_BATCH = 100_000

def convert_sam_rec_to_gff3_rec(r, source, qid_index_dict=None):
    """
    :param r: GMAPSAMRecord record
	:param qid_seen: list of qIDs processed so far -- if redundant, we have to put a unique suffix
    :return SeqRecord ready to be written as GFF3
    """
    if r.sID == '*': # unmapped, counted by the caller
        return None
    t_len = sum(e.end-e.start for e in r.segments)
    seq = Seq('A'*t_len)  # DO NOT CARE since sequence is not written in GFF3
    rec = SeqRecord(seq, r.sID)
    strand = 1 if r.flag.strand == '+' else -1

    # indels = r.num_ins+r.num_del
    # mismatches = r.num_nonmatches
    # matches = r.num_mat_or_sub - r.num_nonmatches

    if qid_index_dict is not None:
        if r.qID in qid_index_dict:
            qid_index_dict[r.qID] += 1
            r.qID += '_dup' + str(qid_index_dict[r.qID])
        else: qid_index_dict[r.qID] += 1

    gene_qualifiers = {"source": source, "ID": r.qID, "Name": r.qID} # for gene record
#    mRNA_qualifiers = {"source": source, "ID": r.qID+'.mRNA', "Name": r.qID+'.mRNA', "Parent": r.qID,
#                       "coverage": "{0:.2f}".format(r.qCoverage*10**2) if r.qCoverage is not None else "NA",
#                       "identity": "{0:.2f}".format(r.identity*10**2),
#                       "matches": matches, "mismatches": mismatches, "indels": indels}

    # gene line, one per record
    top_feature = SeqFeature(FeatureLocation(r.sStart, r.sEnd), type="gene", strand=strand, qualifiers=gene_qualifiers)
    # mRNA line, one per record
    top_feature.sub_features = [] #top_feature.sub_features = [SeqFeature(FeatureLocation(r.sStart, r.sEnd), type="mRNA", strand=strand, qualifiers=mRNA_qualifiers)]

    # exon lines, as many exons per record
    for i,e in enumerate(r.segments):
        _id = "{0}.exon{1}".format(r.qID,i+1)
        exon_qual = {"source": source, "ID": _id, "Name": _id}
        top_feature.sub_features.append(SeqFeature(FeatureLocation(e.start, e.end), type="exon", strand=strand, qualifiers=exon_qual))
    rec.features = [top_feature]
    return rec

def mapped_gff3_recs(reader, source, skipped, qid_index_dict=None):
    """
    Yield the GFF3 records of the mapped alignments; unmapped ones are counted in skipped['unmapped'].
    """
    for r in reader:
        rec = convert_sam_rec_to_gff3_rec(r, source, qid_index_dict)
        if rec is None:
            skipped['unmapped'] += 1
        else:
            yield rec

def _format_id(value: str) -> str:
    """Escape a GFF3 attribute value as BCBio's GFF3 writer does.

    Args:
        value: Attribute value (a transcript ID).

    Returns:
        The value, stripped and percent-encoded except for unreserved
        characters and ":/ ".
    """
    value = value.strip()
    result = value if _SAFE_ID.fullmatch(value) else quote(value, safe=":/ ")

    return result


def _id_hash(value: str) -> int:
    """Return a stable 64-bit hash of a transcript ID.

    Python's hash() changes between processes, so it cannot be used to
    compare IDs found by different workers.

    Args:
        value: Transcript ID as written in the GFF3.

    Returns:
        Unsigned 64-bit integer.
    """
    digest = hashlib.blake2b(value.encode(), digest_size=8).digest()
    result = int.from_bytes(digest, "little")

    return result


def _cigar_exons(cigar: str, start: int) -> list[tuple[int, int]]:
    """Get the genomic exons of an alignment from its CIGAR string.

    Gives the same segments as GMAPSAMRecord.parse_cigar: deletions
    extend the exon and only N operations open an intron.

    Args:
        cigar: CIGAR string of the alignment.
        start: 0-based genomic start of the alignment.

    Returns:
        0-based, half-open (start, end) coordinates of each exon.

    Raises:
        ValueError: If the CIGAR has an operation that SQANTI3 does not
            handle (P) or is malformed.
    """
    if not _VALID_CIGAR.fullmatch(cigar):
        raise ValueError(f"Unrecognized cigar string {cigar}!")
    # split() leaves the exon blocks at even positions and the intron
    # lengths at odd positions.
    pieces = _INTRON.split(cigar)
    exons = []
    exon_start = start
    for k in range(0, len(pieces), 2):
        exon_end = exon_start + sum(map(int, _REF_LEN.findall(pieces[k])))
        if k + 1 < len(pieces):
            exons.append((exon_start, exon_end))
            exon_start = exon_end + int(pieces[k + 1])
        elif exon_end != exon_start:
            exons.append((exon_start, exon_end))

    return exons


def _record_strand(fields: list[str], strand_source: str) -> str:
    """Get the transcript strand of a SAM record.

    Args:
        fields: Tab-separated fields of the SAM record.
        strand_source: "tag" or "flag", see transcript_strand.

    Returns:
        Strand of the transcript.
    """
    ts_tag = None
    xs_tag = None
    for tag in fields[11:]:
        if tag.startswith("ts:A:"):
            ts_tag = tag[5:]
        elif tag.startswith("XS:A:"):
            xs_tag = tag[5:]
    flag_strand = "-" if int(fields[1]) & 16 else "+"
    result = transcript_strand(flag_strand, ts_tag, xs_tag, strand_source)

    return result


def _gff3_lines(fields: list[str], source: str, strand_source: str) -> tuple[str, str]:
    """Write the GFF3 lines of one mapped primary alignment.

    The lines are byte-identical to the ones that BCBio wrote from
    convert_sam_rec_to_gff3_rec: a sequence-region directive, a gene line
    and one exon line per exon.

    Args:
        fields: Tab-separated fields of the SAM record.
        source: Value of the source column (genome name).
        strand_source: "tag" or "flag", see transcript_strand.

    Returns:
        The transcript ID as written in the GFF3, and the GFF3 lines.
    """
    chrom = fields[2]
    exons = _cigar_exons(fields[5], int(fields[3]) - 1)
    strand = _record_strand(fields, strand_source)
    tid = _format_id(fields[0])
    lines = []
    t_len = sum(end - start for start, end in exons)
    if t_len > 0:
        lines.append(f"##sequence-region {chrom} 1 {t_len}\n")
    lines.append(f"{chrom}\t{source}\tgene\t{exons[0][0] + 1}\t{exons[-1][1]}\t.\t"
                 f"{strand}\t.\tID={tid};Name={tid}\n")
    for i, (start, end) in enumerate(exons, 1):
        lines.append(f"{chrom}\t{source}\texon\t{start + 1}\t{end}\t.\t{strand}\t.\t"
                     f"ID={tid}.exon{i};Name={tid}.exon{i};Parent={tid}\n")
    result = (tid, "".join(lines))

    return result


def _block_primary_records(sam_filename: str, block_start: int,
                           block_end: int) -> Iterator[list[str]]:
    """Read the primary SAM records whose line starts in a byte range.

    Args:
        sam_filename: Input SAM file.
        block_start: First byte of the range.
        block_end: Byte after the range.

    Yields:
        Tab-separated fields of each primary record, unmapped ones (chrom
        "*") included, in file order.
    """
    with open(sam_filename, "rb") as sam:
        # Start at the first line that begins at or after block_start; the
        # line that crosses it belongs to the previous block.
        if block_start > 0:
            sam.seek(block_start - 1)
            sam.readline()
        position = sam.tell()
        raw = sam.readline() if position < block_end else b""
        while raw:
            position += len(raw)
            line = raw.decode().strip()
            if line and not line.startswith("@"):
                fields = line.split("\t")
                if not int(fields[1]) & _NON_PRIMARY:
                    yield fields
            raw = sam.readline() if position < block_end else b""


def _convert_block(sam_filename: str, block_start: int, block_end: int,
                   part_filename: str, source: str,
                   strand_source: str) -> tuple[int, bytes]:
    """Convert the SAM records whose line starts in a byte range.

    Args:
        sam_filename: Input SAM file.
        block_start: First byte of the range.
        block_end: Byte after the range.
        part_filename: GFF3 file (without header) written for the range.
        source: Value of the source column (genome name).
        strand_source: "tag" or "flag", see transcript_strand.

    Returns:
        Number of unmapped records skipped, and the 64-bit hashes of the
        transcript IDs written, in order, as the bytes of an array("Q").
    """
    n_unmapped = 0
    hashes = array("Q")
    with open(part_filename, "w") as out:
        for fields in _block_primary_records(sam_filename, block_start, block_end):
            if fields[2] == "*":
                n_unmapped += 1
            else:
                tid, text = _gff3_lines(fields, source, strand_source)
                out.write(text)
                hashes.append(_id_hash(tid))
    result = (n_unmapped, hashes.tobytes())

    return result


def _copy_renaming_duplicates(part_filename: str, out, duplicated: set[int],
                              seen: Counter) -> None:
    """Copy a GFF3 block, renaming repeated transcript IDs.

    The second and later transcripts with the same ID get the suffix
    _dup2, _dup3... in the ID, the Name and their exons, as the BCBio-based
    converter did. Only IDs whose hash is in duplicated are counted, so a
    hash collision never renames a transcript.

    Args:
        part_filename: GFF3 block written by _convert_block.
        out: Open output file.
        duplicated: Hashes that appear more than once in the whole input.
        seen: Times each candidate ID has been seen so far; updated.
    """
    new_id = None
    with open(part_filename) as part:
        for line in part:
            fields = line.split("\t")
            if len(fields) == 9 and fields[2] == "gene":
                tid = fields[8][3:fields[8].index(";")]
                new_id = None
                if _id_hash(tid) in duplicated:
                    seen[tid] += 1
                    if seen[tid] > 1:
                        new_id = f"{tid}_dup{seen[tid]}"
                        fields[8] = f"ID={new_id};Name={new_id}\n"
            elif len(fields) == 9 and new_id is not None:
                exon = fields[8].split(";", 1)[0].rsplit(".exon", 1)[1]
                fields[8] = f"ID={new_id}.exon{exon};Name={new_id}.exon{exon};Parent={new_id}\n"
            out.write("\t".join(fields))


def convert_sam_to_gff3(sam_filename, output_gff3, source, cpus=1, strand_source="tag", out=None):
    """
    Convert the primary alignments of a SAM file into GFF3 (one gene and its
    exons per alignment). The SAM is split into byte ranges that are
    converted in parallel with up to `cpus` processes, and the output is the
    same whatever the number of processes.

    :param strand_source: "tag" orients each transcript with the ts (minimap2)
        or XS tag and falls back to the SAM flag; "flag" always uses the flag.
    :param out: open text stream (e.g. the input pipe of gffread) to write the
        GFF3 to instead of the file output_gff3, whose name then only places the
        temporary blocks
    :return: number of unmapped records skipped
    """
    size = os.path.getsize(sam_filename)
    n_blocks = max(1, cpus) if size >= _MIN_PARALLEL_BYTES else 1
    bounds = [size * i // n_blocks for i in range(n_blocks + 1)]
    parts = [f"{output_gff3}.part{i}" for i in range(n_blocks)]
    jobs = [(sam_filename, bounds[i], bounds[i + 1], parts[i], source, strand_source)
            for i in range(n_blocks)]
    if n_blocks == 1:
        results = [_convert_block(*jobs[0])]
    else:
        with ProcessPoolExecutor(max_workers=n_blocks) as pool:
            results = list(pool.map(_convert_block, *zip(*jobs)))

    # Repeated IDs (e.g. two reads whose names are equal after cleaning) are
    # renamed in input order. Only 8 bytes per transcript are kept to find
    # them, instead of every ID.
    ids = np.frombuffer(b"".join(hashes for _, hashes in results), dtype=np.uint64)
    unique_ids, counts = np.unique(ids, return_counts=True)
    duplicated = set(unique_ids[counts > 1].tolist())
    seen = Counter()
    gff3 = open(output_gff3, "w") if out is None else out
    gff3.write("##gff-version 3\n")
    for part in parts:
        if duplicated:
            _copy_renaming_duplicates(part, gff3, duplicated, seen)
        else:
            with open(part) as f:
                shutil.copyfileobj(f, gff3)
        os.remove(part)
    if out is None:
        gff3.close()

    return sum(n_unmapped for n_unmapped, _ in results)


def _genepred_exons(exons: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Give the exons of an alignment as gffread -T leaves them.

    gffread swaps the coordinates of a GFF3 exon whose end is before its
    start (a zero-length exon, written as start + 1 > end) and merges the
    exons that touch or overlap. gtfToGenePred keeps the exons as they are.

    Args:
        exons: 0-based, half-open exons from _cigar_exons.

    Returns:
        0-based, half-open exons, sorted and merged.

    Raises:
        IndexError: If there is no exon (as the GFF3 conversion).
    """
    fixed = sorted((start - 1, start + 1) if end == start else (start, end)
                   for start, end in exons)
    result = [fixed[0]]
    for start, end in fixed[1:]:
        if start <= result[-1][1]:
            result[-1] = (result[-1][0], max(result[-1][1], end))
        else:
            result.append((start, end))

    return result


def _genepred_record(fields: list[str],
                     strand_source: str) -> tuple[str, str, int, int, bytes]:
    """Write the genePred line of one mapped primary alignment, without
    its name.

    The line is the one that gtfToGenePred -genePredExt writes from the
    GTF that gffread -T makes of the GFF3 of _gff3_lines: no CDS (cdsStart
    and cdsEnd at txEnd), no name2 and no exon frames.

    Args:
        fields: Tab-separated fields of the SAM record.
        strand_source: "tag" or "flag", see transcript_strand.

    Returns:
        The transcript ID as written in the GFF3, the chromosome, txStart,
        txEnd, and the line from the chromosome column on.
    """
    chrom = fields[2]
    exons = _genepred_exons(_cigar_exons(fields[5], int(fields[3]) - 1))
    strand = _record_strand(fields, strand_source)
    tx_start = exons[0][0]
    tx_end = exons[-1][1]
    n_exons = len(exons)
    starts = "".join(f"{start}," for start, _ in exons)
    ends = "".join(f"{end}," for _, end in exons)
    text = (f"{chrom}\t{strand}\t{tx_start}\t{tx_end}\t{tx_end}\t{tx_end}\t"
            f"{n_exons}\t{starts}\t{ends}\t0\t\tnone\tnone\t{'-1,' * n_exons}\n")
    result = (_format_id(fields[0]), chrom, tx_start, tx_end, text.encode())

    return result


def _genepred_block(sam_filename: str, block_start: int, block_end: int,
                    part_filename: str, strand_source: str
                    ) -> tuple[int, bytes, list[str], bytes, bytes, bytes, bytes]:
    """Write the genePred lines of the SAM records whose line starts in a
    byte range, without their names.

    Args:
        sam_filename: Input SAM file.
        block_start: First byte of the range.
        block_end: Byte after the range.
        part_filename: File written with the lines, in SAM order.
        strand_source: "tag" or "flag", see transcript_strand.

    Returns:
        Number of unmapped records skipped; the transcript IDs joined by
        newlines (bytes); the chromosomes in order of first appearance;
        and, per line, the index of its chromosome in that list, txStart,
        txEnd and the length of the line, as the bytes of arrays "I", "q",
        "q" and "Q".
    """
    n_unmapped = 0
    ids = []
    chroms = {}
    chrom_index = array("I")
    starts = array("q")
    ends = array("q")
    lengths = array("Q")
    with open(part_filename, "wb") as out:
        for fields in _block_primary_records(sam_filename, block_start, block_end):
            if fields[2] == "*":
                n_unmapped += 1
            else:
                tid, chrom, start, end, text = _genepred_record(fields, strand_source)
                out.write(text)
                ids.append(tid)
                chrom_index.append(chroms.setdefault(chrom, len(chroms)))
                starts.append(start)
                ends.append(end)
                lengths.append(len(text))
    result = (n_unmapped, "\n".join(ids).encode(), list(chroms),
              chrom_index.tobytes(), starts.tobytes(), ends.tobytes(),
              lengths.tobytes())

    return result


def _rename_duplicates(ids: np.ndarray) -> np.ndarray:
    """Rename repeated transcript IDs as convert_sam_to_gff3 does.

    The second and later transcripts with the same ID, in input order, get
    the suffix _dup2, _dup3...

    Args:
        ids: Transcript IDs in input order (bytes array).

    Returns:
        The IDs, renamed (the same array when no ID is repeated).
    """
    unique_ids, counts = np.unique(ids, return_counts=True)
    repeated = unique_ids[counts > 1]
    result = ids
    if len(repeated):
        renamed = ids.tolist()
        seen = Counter()
        for k in np.flatnonzero(np.isin(ids, repeated)).tolist():
            seen[renamed[k]] += 1
            if seen[renamed[k]] > 1:
                renamed[k] = renamed[k] + f"_dup{seen[renamed[k]]}".encode()
        result = np.array(renamed, dtype="S")

    return result


def convert_sam_to_genepred(sam_filename: str, output_genepred: str, cpus: int = 1,
                            strand_source: str = "tag") -> int:
    """Convert the primary alignments of a SAM file into the genePred that
    convert_sam_to_gff3, gffread -T and gtfToGenePred -genePredExt make of
    it, without the GFF3 and the GTF.

    The SAM is converted in byte ranges in parallel, as convert_sam_to_gff3
    does. The records are then written in the order of the GTF of gffread:
    chromosomes in order of first appearance, then by start, end and
    transcript ID (compared byte by byte, as strcmp).

    Args:
        sam_filename: Input SAM file.
        output_genepred: genePred file to write.
        cpus: Processes that convert blocks of the SAM in parallel.
        strand_source: "tag" or "flag", see transcript_strand.

    Returns:
        Number of unmapped records skipped.
    """
    size = os.path.getsize(sam_filename)
    n_blocks = max(1, cpus) if size >= _MIN_PARALLEL_BYTES else 1
    bounds = [size * i // n_blocks for i in range(n_blocks + 1)]
    parts = [f"{output_genepred}.part{i}" for i in range(n_blocks)]
    jobs = [(sam_filename, bounds[i], bounds[i + 1], parts[i], strand_source)
            for i in range(n_blocks)]
    if n_blocks == 1:
        results = [_genepred_block(*jobs[0])]
    else:
        with ProcessPoolExecutor(max_workers=n_blocks) as pool:
            results = list(pool.map(_genepred_block, *zip(*jobs)))

    # One entry per line, blocks in input order
    rank = {}
    ranks = []
    ids = []
    for _, block_ids, chroms, chrom_index, _, _, _ in results:
        block_ranks = np.array([rank.setdefault(chrom, len(rank)) for chrom in chroms],
                               dtype=np.int64)
        ranks.append(block_ranks[np.frombuffer(chrom_index, dtype=np.uint32)])
        ids.extend(block_ids.split(b"\n") if block_ids else [])
    ids = _rename_duplicates(np.array(ids, dtype="S"))
    starts = np.concatenate([np.frombuffer(r[4], dtype=np.int64) for r in results])
    ends = np.concatenate([np.frombuffer(r[5], dtype=np.int64) for r in results])
    lengths = [np.frombuffer(r[6], dtype=np.uint64) for r in results]
    part_of = np.repeat(np.arange(n_blocks), [len(x) for x in lengths])
    offsets = np.concatenate([np.cumsum(x) - x for x in lengths])
    lengths = np.concatenate(lengths)
    order = np.lexsort((ids, ends, starts, np.concatenate(ranks)))

    # The lines are copied from the blocks (mapped in memory, not read
    # whole) in the sorted order, a batch of indices at a time
    maps = []
    for part in parts:
        with open(part, "rb") as handle:
            maps.append(mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)
                        if os.path.getsize(part) else b"")
    with open(f"{output_genepred}.tmp", "wb") as out:
        for i in range(0, len(order), _GENEPRED_BATCH):
            batch = order[i:i + _GENEPRED_BATCH]
            for name, part, offset, length in zip(ids[batch].tolist(), part_of[batch].tolist(),
                                                  offsets[batch].tolist(),
                                                  lengths[batch].tolist()):
                out.write(name + b"\t" + maps[part][offset:offset + length])
    for part_map, part in zip(maps, parts):
        if part_map:
            part_map.close()
        os.remove(part)
    os.rename(f"{output_genepred}.tmp", output_genepred)

    return sum(r[0] for r in results)

def main():
    from argparse import ArgumentParser

    parser = ArgumentParser("Convert SAM to GFF3 format using BCBio GFF")
    parser.add_argument("sam_filename")
    parser.add_argument("-i", "--input_fasta", default=None, help="(Optional) input fasta. If given, coverage will be calculated.")
    parser.add_argument("-s", "--source", required=True, help="source name (ex: hg38, mm10)")

    args = parser.parse_args()

    if not args.sam_filename.endswith('.sam'):
        print("Only accepts files ending in .sam. Abort!", file=sys.stderr)
        sys.exit(-1)

    prefix = args.sam_filename[:-4]
    output_gff3 = prefix + '.gff3'

    q_dict = None
    if args.input_fasta is not None:
        q_dict = dict((r.id, len(r.seq)) for r in SeqIO.parse(open(args.input_fasta), 'fasta'))

    skipped = Counter()
    with open(output_gff3, 'w') as f:
        reader = GMAPSAMReader(args.sam_filename, True, query_len_dict=q_dict)
        BCBio_GFF.write(mapped_gff3_recs(reader, args.source, skipped), f)

    print("Skipped {0} unmapped records.".format(skipped['unmapped']), file=sys.stderr)
    print("Output written to {0}.".format(output_gff3), file=sys.stderr)

if __name__ == "__main__":
    main()
