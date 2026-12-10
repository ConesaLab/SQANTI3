import os, sys
import gzip
import shutil

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.parallel import concat_tables, concat_sams

HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr22\tLN:50818468\n"

def write(path, content):
    path.write_text(content)
    return str(path)

# concat_sams

def test_concat_sams_keeps_one_header(tmp_path):
    sam1 = write(tmp_path / "0.sam", HEADER + "@PG\tID:minimap2\tCL:chunk0\nPB.1.1\t0\tchr22\t100\t60\t50M\t*\t0\t0\t*\t*\n")
    sam2 = write(tmp_path / "1.sam", HEADER + "@PG\tID:minimap2\tCL:chunk1\nPB.2.1\t0\tchr22\t500\t60\t50M\t*\t0\t0\t*\t*\n"
                                             "PB.2.1\t2048\tchr22\t900\t60\t50H20M\t*\t0\t0\t*\t*\n")
    out = tmp_path / "combined.sam"
    concat_sams([sam1, sam2], str(out))

    lines = out.read_text().splitlines()
    assert [l for l in lines if l.startswith("@")] == HEADER.splitlines() + ["@PG\tID:minimap2\tCL:chunk0"]
    assert [l.split("\t")[0] for l in lines if not l.startswith("@")] == ["PB.1.1", "PB.2.1", "PB.2.1"]

# concat_tables

def test_concat_tables_keeps_one_header(tmp_path):
    t1 = write(tmp_path / "0.txt", "isoform\tvalue\nPB.1.1\t1\n")
    t2 = write(tmp_path / "1.txt", "isoform\tvalue\nPB.2.1\t2\nPB.3.1\t3\n")
    out = tmp_path / "combined.txt"
    assert concat_tables([t1, t2], str(out)) == 3
    assert out.read_text() == "isoform\tvalue\nPB.1.1\t1\nPB.2.1\t2\nPB.3.1\t3\n"

def test_concat_tables_skips_missing_files(tmp_path):
    # e.g. the supplementary report only exists in the chunks that had split alignments
    t2 = write(tmp_path / "1.txt", "isoform\tvalue\nPB.2.1\t2\n")
    out = tmp_path / "combined.txt"
    assert concat_tables([str(tmp_path / "0.txt"), t2], str(out)) == 1
    assert out.read_text() == "isoform\tvalue\nPB.2.1\t2\n"

def test_concat_tables_removes_inputs(tmp_path):
    t1 = write(tmp_path / "0.txt", "isoform\tvalue\nPB.1.1\t1\n")
    t2 = write(tmp_path / "1.txt", "isoform\tvalue\nPB.2.1\t2\n")
    out = tmp_path / "combined.txt"
    assert concat_tables([t1, str(tmp_path / "2.txt"), t2], str(out), remove_inputs=True) == 2
    assert out.read_text() == "isoform\tvalue\nPB.1.1\t1\nPB.2.1\t2\n"
    assert not os.path.exists(t1) and not os.path.exists(t2)

def test_concat_tables_no_inputs_writes_nothing(tmp_path):
    out = tmp_path / "combined.txt"
    assert concat_tables([str(tmp_path / "0.txt"), str(tmp_path / "1.txt")], str(out)) == 0
    assert not out.exists()

# split_fasta_input

from Bio import SeqIO
import pytest
from src.parallel import split_fasta_input

def fastq_text(n, length=100):
    return "".join(f"@read{i} runid=x\n{'ACGT' * (length // 4)}\n+\n{'>' + 'I' * (length - 1)}\n" for i in range(n))

def chunk_ids(split_outs):
    return [[r.id for r in SeqIO.parse(fasta, "fasta")] for _, fasta in split_outs]

def test_split_fastq_into_fasta_chunks(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(fastq_text(10))
    split_outs = split_fasta_input(str(fastq), str(tmp_path / "splits"), 2)

    assert len(split_outs) == 2
    ids = chunk_ids(split_outs)
    assert ids[0] + ids[1] == [f"read{i}" for i in range(10)]  # all reads, in input order
    assert all(len(chunk) > 0 for chunk in ids)
    for d, fasta in split_outs:
        assert os.path.dirname(fasta) == d
        assert open(fasta).read().startswith(">")  # chunks are FASTA

def test_split_fasta_one_chunk(tmp_path):
    fasta = tmp_path / "isoforms.fasta"
    fasta.write_text(">PB.1.1\nACGT\n>PB.2.1\nACGT\n")
    split_outs = split_fasta_input(str(fasta), str(tmp_path / "splits"), 1)
    assert chunk_ids(split_outs) == [["PB.1.1", "PB.2.1"]]

def test_split_never_more_chunks_than_requested(tmp_path):
    fastq = tmp_path / "reads.fastq"
    fastq.write_text(fastq_text(50))
    split_outs = split_fasta_input(str(fastq), str(tmp_path / "splits"), 3)
    assert len(split_outs) <= 3
    assert sum(len(chunk) for chunk in chunk_ids(split_outs)) == 50

def test_split_empty_input(tmp_path):
    empty = tmp_path / "empty.fasta"
    empty.write_text("")
    with pytest.raises(ValueError):
        split_fasta_input(str(empty), str(tmp_path / "splits"), 2)

@pytest.mark.parametrize("name", ["test_isoforms.fasta", "test_isoforms.fastq"])
@pytest.mark.parametrize("chunks", [2, 3, 4])
def test_split_gzipped_like_plain(tmp_path, name, chunks):
    """A gzipped input is split into exactly the same chunks as the decompressed file."""
    plain = os.path.join(main_path, "test", "test_data", "isoforms", name)
    gz = tmp_path / (name + ".gz")
    with open(plain, "rb") as f_in, gzip.open(gz, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)

    plain_chunks = chunk_ids(split_fasta_input(plain, str(tmp_path / "plain"), chunks))
    gz_chunks = chunk_ids(split_fasta_input(str(gz), str(tmp_path / "gz"), chunks))
    assert len(plain_chunks) > 1
    assert gz_chunks == plain_chunks

# split_input_run on a GTF

def gtf_line(feature, start, end, tid):
    return (f"chr1\tBambu\t{feature}\t{start}\t{end}\t.\t+\t.\t"
            f"gene_id \"G{tid}\"; transcript_id \"T{tid}\";\n")

def split_gtf(tmp_path, monkeypatch, content, chunks):
    """Split a GTF as split_input_run does, without running the chunks."""
    from types import SimpleNamespace
    from src import parallel
    monkeypatch.setattr(parallel, "run_workers", lambda *a, **k: None)
    gtf = write(tmp_path / "in.gtf", content)
    args = SimpleNamespace(isoforms=gtf, chunks=chunks, fasta=False, aligned=False, cpus=chunks,
                           output="out")
    dirs = parallel.split_input_run(args, str(tmp_path / "splits") + "/")
    result = [(tmp_path / "splits" / d / f"in.gtf.split{d.rstrip('/').split('/')[-1]}").read_text()
              for d in dirs]

    return result

def test_split_gtf_keeps_interleaved_transcript_in_one_chunk(tmp_path, monkeypatch):
    # Bambu writes the exons by position: T1 has exons after the lines of T2 and T3
    content = (gtf_line("transcript", 100, 900, 1) + gtf_line("exon", 100, 200, 1)
               + gtf_line("transcript", 300, 400, 2) + gtf_line("exon", 300, 400, 2)
               + gtf_line("transcript", 500, 600, 3) + gtf_line("exon", 500, 600, 3)
               + gtf_line("exon", 800, 900, 1))
    chunks = split_gtf(tmp_path, monkeypatch, content, 3)

    assert len(chunks) > 1
    with_t1 = [c for c in chunks if 'transcript_id "T1"' in c]
    assert len(with_t1) == 1
    assert with_t1[0].count('transcript_id "T1"') == 3
    assert sorted("".join(chunks).splitlines()) == sorted(content.splitlines())

def test_split_gtf_grouped_transcripts_split_at_transcript_lines(tmp_path, monkeypatch):
    content = "".join(gtf_line("transcript", 100 * i, 100 * i + 50, i)
                      + gtf_line("exon", 100 * i, 100 * i + 50, i) for i in range(1, 5))
    chunks = split_gtf(tmp_path, monkeypatch, content, 2)

    lines = content.splitlines(keepends=True)
    assert chunks == ["".join(lines[:4]), "".join(lines[4:])]
