import os,sys,pytest
import logging
main_path = os.path.join(os.path.dirname(os.path.realpath(__file__)), "../..")
sys.path.append(main_path)
from src.commands import get_aligner_command


# Mock the global command templates
@pytest.fixture(autouse=True)
def mock_cmd_templates(monkeypatch):
    monkeypatch.setattr('src.commands.GMAP_CMD', "gmap -t {cpus} -d {name} -D {dir} --sense-force {i} > {o}")
    monkeypatch.setattr('src.commands.MINIMAP2_CMD', "minimap2 -ax splice --secondary=no -C5 -uf -t {cpus} {g} {i} > {o}")
    monkeypatch.setattr('src.commands.DESALT_CMD', "deSALT aln -t {cpus} {dir} {i} -o {o}")
    monkeypatch.setattr('src.commands.ULTRA_CMD', "uLTRA map -t {cpus} --prefix {prefix} -g {g} -a {a} -i {i} -o {o_dir}")

@pytest.fixture
def default_args():
    return {
        "genome": "genome.fa",
        "isoforms": "iso.fa",
        "annotation": "anno.gtf",
        "outdir": "/out",
        "corrSAM": "out.sam",
        "n_cpu": 4,
        "gmap_index": "/index/gmap"
    }
# Create a fixture for the tester logger
@pytest.fixture
def tester_logger():
    # Define a logger for testing
    logger = logging.getLogger("tester_logger")

    logger.setLevel(logging.INFO)
    # Return the logger
    return logger

def test_gmap_command(default_args, tester_logger):
    cmd = get_aligner_command("gmap", **default_args, logger=tester_logger)
    expected = "gmap -t 4 -d gmap -D /index --sense-force iso.fa > out.sam"
    assert cmd == expected
    expected = "gmap -t 4 -d gmap -D /index --sense-force iso.fa > out.sam"
    assert cmd == expected

def test_minimap2_command(default_args, tester_logger):
    cmd = get_aligner_command("minimap2", **default_args, logger=tester_logger)
    expected = "minimap2 -ax splice --secondary=no -C5 -uf -t 4 genome.fa iso.fa > out.sam"
    assert cmd == expected

def test_desalt_command(default_args, tester_logger):
    cmd = get_aligner_command("deSALT", **default_args, logger=tester_logger)
    expected = "deSALT aln -t 4 /index/gmap iso.fa -o out.sam"
    assert cmd == expected

def test_ultra_command(default_args, tester_logger):
    cmd = get_aligner_command("uLTRA", **default_args, logger=tester_logger)
    expected = "uLTRA map -t 4 --prefix ../out -g genome.fa -a anno.gtf -i iso.fa -o /out/uLTRA_out/"
    assert cmd == expected

def test_invalid_aligner(default_args,caplog,tester_logger):
    caplog.set_level(logging.ERROR)
    with pytest.raises(ValueError):
        get_aligner_command("invalid_aligner", **default_args,logger=tester_logger)
    assert "Unsupported aligner choice: invalid_aligner" in caplog.text

def test_output_capture(default_args, caplog,tester_logger):
    caplog.set_level(logging.INFO)
    get_aligner_command("gmap", **default_args,logger=tester_logger)
    assert "****Aligning reads with GMAP..." in caplog.text
def test_minimap2_default_max_intron(default_args, tester_logger, monkeypatch):
    # Use the real template, not the mocked one: -G must allow introns > 200 kb (issue #216)
    monkeypatch.undo()
    cmd = get_aligner_command("minimap2", **default_args, logger=tester_logger)
    expected = "minimap2 -ax splice --secondary=no -C5 -uf -G 2000000 -t 4 genome.fa iso.fa > out.sam"
    assert cmd == expected


def test_genepred_in_pieces_is_identical(tmp_path, monkeypatch):
    """Converting the GTF a few transcripts at a time gives the genePred of the whole GTF."""
    import shutil
    from src import commands
    gtf = os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.gtf")
    genepreds = []
    for piece_transcripts in (10**6, 3):
        monkeypatch.setattr(commands, "GENEPRED_PIECE_TRANSCRIPTS", piece_transcripts)
        run_dir = tmp_path / str(piece_transcripts)
        run_dir.mkdir()
        shutil.copy(gtf, run_dir / "test_corrected.gtf")
        genepreds.append(open(commands.GTF_to_genePred(str(run_dir / "test_corrected.gtf"))).read())
        assert sorted(os.listdir(run_dir)) == ["logs", "test_corrected.genePred", "test_corrected.gtf"]
    assert genepreds[0].count("\n") == 40
    assert genepreds[1] == genepreds[0]

def test_td2_without_orf_candidates_skips_predict(tmp_path, monkeypatch):
    # A chunk with only a short isoform: TD2.LongOrfs leaves longest_orfs.pep empty
    from src import commands
    from src.parsers import parse_TD2
    fasta = tmp_path / "S1_corrected.fasta"
    fasta.write_text(">PB.1.1\nACGT\n")
    (tmp_path / "TD2").mkdir()
    calls = []

    def fake_run_command(cmd, *args, **kwargs):
        calls.append(cmd)
        if cmd.startswith("TD2.LongOrfs"):
            (tmp_path / "TD2" / "longest_orfs.pep").write_text("")

    monkeypatch.setattr(commands, "run_command", fake_run_command)
    orf_output = commands.run_td2(str(fasta), None, 0.5, 1)

    assert len(calls) == 1
    assert os.path.getsize(orf_output) == 0
    assert parse_TD2(str(tmp_path / "S1_corrected.faa"), orf_output) == {}
