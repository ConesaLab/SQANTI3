
import logging
from typing import Dict
import pytest
from Bio import SeqIO
from pathlib import Path
import sys, os
import gzip


main_path=os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.helpers import (
    process_gtf_line, rename_isoform_seqids, get_corr_filenames, get_isoform_hits_name, 
    get_class_junc_filenames, get_omitted_name, find_isoform_id_collisions, read_fasta_fastq, is_fastq_file, uncompressed_size
)


class TestRenameIsoformSeqids:
    """Test suite for rename_isoform_seqids function."""
    
    @pytest.fixture
    def mock_fasta_file(self):
        """Fixture to return the path to the mock FASTA file."""
        return Path(main_path, "test", "test_data", "isoforms", "isoform_mock.fasta")

    @pytest.fixture
    def mock_fastq_file(self):
        """Fixture to return the path to the mock FASTQ file."""
        return Path(main_path, "test", "test_data", "isoforms", "isoform_mock.fastq")

    @pytest.fixture
    def mock_gz_file(self):
        """Fixture to return the path to the mock gzipped FASTA file."""
        return Path(main_path, "test", "test_data", "isoforms", "isoform_mock.fasta.gz")

    def renamed_ids(self, fasta):
        with open(fasta) as h:
            return [record.id for record in SeqIO.parse(h, "fasta")]

    def test_rename_isoform_seqids_fasta(self, mock_fasta_file, tmp_path):
        """Test renaming IDs in a standard FASTA file."""
        result_file = rename_isoform_seqids(str(mock_fasta_file), str(tmp_path))

        assert result_file == str(tmp_path / "isoform_mock.renamed.fasta")
        assert self.renamed_ids(result_file) == ["PB.1.1", "PB.2.1", "PBfusion.3.1"]

    def test_rename_isoform_seqids_fastq(self, mock_fastq_file, tmp_path):
        """Test renaming IDs in a FASTQ file (output is FASTA)."""
        result_file = rename_isoform_seqids(str(mock_fastq_file), str(tmp_path))

        assert result_file == str(tmp_path / "isoform_mock.renamed.fasta")
        assert self.renamed_ids(result_file) == ["PB.1.1", "PB.2.1", "PBfusion.3.1"]

    def test_rename_isoform_seqids_gz(self, mock_gz_file, tmp_path):
        """Test renaming IDs in a gzipped FASTA file."""
        result_file = rename_isoform_seqids(str(mock_gz_file), str(tmp_path))

        assert result_file == str(tmp_path / "isoform_mock.renamed.fasta")
        assert self.renamed_ids(result_file) == ["PB.1.1", "PB.2.1", "PBfusion.3.1"]

    def test_rename_isoform_seqids_fastq_keeps_quality(self, mock_fastq_file, tmp_path):
        """With keep_quality, a FASTQ input gives a FASTQ with its qualities and the cleaned up IDs."""
        result_file = rename_isoform_seqids(str(mock_fastq_file), str(tmp_path), keep_quality=True)

        assert result_file == str(tmp_path / "isoform_mock.renamed.fastq")
        renamed = list(read_fasta_fastq(result_file, with_quality=True))
        original = list(read_fasta_fastq(str(mock_fastq_file), with_quality=True))
        assert [title for title, _, _ in renamed] == ["PB.1.1", "PB.2.1", "PBfusion.3.1"]
        assert [r[1:] for r in renamed] == [r[1:] for r in original]

    def test_rename_isoform_seqids_fasta_with_keep_quality(self, mock_fasta_file, tmp_path):
        """A FASTA input has no qualities, so the output stays FASTA."""
        result_file = rename_isoform_seqids(str(mock_fasta_file), str(tmp_path), keep_quality=True)

        assert result_file == str(tmp_path / "isoform_mock.renamed.fasta")
        assert self.renamed_ids(result_file) == ["PB.1.1", "PB.2.1", "PBfusion.3.1"]

    def test_rename_isoform_seqids_mixed_quality_aborts(self, tmp_path):
        """A SAM whose first record has qualities and a later one has not cannot be a FASTQ."""
        sam = tmp_path / "reads.sam"
        sam.write_text("r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
                       "r2\t4\t*\t0\t0\t*\t*\t0\t0\tGGCC\t*\n")
        with pytest.raises(ValueError, match="r2 has no base qualities"):
            rename_isoform_seqids(str(sam), str(tmp_path), keep_quality=True)

    def test_rename_isoform_seqids_arbitrary_format(self, tmp_path):
        """Test that any ID format is accepted and properly cleaned."""
        arbitrary_fasta = tmp_path / "arbitrary_format.fasta"
        arbitrary_fasta.write_text(">ENST00000456328|additional_info some description\nACGTACGT\n"
                                   ">transcript_123 gene=ABC\nGCTAGCTA\n"
                                   ">simple_id\nATATATAT\n")
        out_dir = tmp_path / "out"
        out_dir.mkdir()

        result_file = rename_isoform_seqids(str(arbitrary_fasta), str(out_dir))

        assert result_file == str(out_dir / "arbitrary_format.renamed.fasta")
        assert self.renamed_ids(result_file) == ["ENST00000456328", "transcript_123", "simple_id"]

    def test_rename_isoform_seqids_writes_nothing_next_to_input(self, tmp_path):
        """The renamed copy goes to out_dir only: the input folder may be read-only (issue #611)."""
        in_dir = tmp_path / "input"
        in_dir.mkdir()
        fasta = in_dir / "isoforms.fasta"
        fasta.write_text(">PB.1.1|x\nACGT\n")
        out_dir = tmp_path / "out"
        out_dir.mkdir()

        rename_isoform_seqids(str(fasta), str(out_dir))

        assert sorted(os.listdir(in_dir)) == ["isoforms.fasta"]
        assert sorted(os.listdir(out_dir)) == ["isoforms.renamed.fasta"]


class TestReadFastaFastq:
    """Test suite for read_fasta_fastq and is_fastq_file."""

    def test_fasta_multiline(self, tmp_path):
        fasta = tmp_path / "isoforms.fasta"
        fasta.write_text(">PB.1.1|info desc\nACGT\nTTGG\n>PB.2.1\nCCCC\n")
        assert not is_fastq_file(str(fasta))
        assert list(read_fasta_fastq(str(fasta))) == [("PB.1.1|info desc", "ACGTTTGG"), ("PB.2.1", "CCCC")]

    def test_fastq(self, tmp_path):
        # The second quality line starts with '>', which a FASTA parser would take as a header
        fastq = tmp_path / "reads.fastq"
        fastq.write_text("@read1 runid=x\nACGT\n+\nIIII\n@read2\nGGCC\n+\n>III\n")
        assert is_fastq_file(str(fastq))
        assert list(read_fasta_fastq(str(fastq))) == [("read1 runid=x", "ACGT"), ("read2", "GGCC")]

    def test_gzipped_fastq(self, tmp_path):
        fastq = tmp_path / "reads.fastq.gz"
        with gzip.open(fastq, "wt") as f:
            f.write("@read1\nACGT\n+\nIIII\n")
        assert is_fastq_file(str(fastq))
        assert list(read_fasta_fastq(str(fastq))) == [("read1", "ACGT")]


class TestUncompressedSize:
    """Test suite for uncompressed_size."""

    def test_plain_file(self, tmp_path):
        fasta = tmp_path / "isoforms.fasta"
        fasta.write_text(">PB.1.1\nACGT\n")
        assert uncompressed_size(str(fasta)) == os.path.getsize(fasta)

    def test_gzipped_file(self, tmp_path):
        content = "@read1\nACGT\n+\nIIII\n" * 1000
        fastq = tmp_path / "reads.fastq.gz"
        with gzip.open(fastq, "wt") as f:
            f.write(content)
        assert uncompressed_size(str(fastq)) == len(content)
        assert os.path.getsize(fastq) < len(content)


class TestFindIsoformIdCollisions:
    """Test suite for find_isoform_id_collisions function."""

    def test_no_collisions(self):
        for name in ["isoform_mock.fasta", "isoform_mock.fastq", "isoform_mock.fasta.gz"]:
            assert find_isoform_id_collisions(os.path.join(main_path, "test", "test_data", "isoforms", name)) == {}

    def test_collisions_fasta(self, tmp_path):
        fasta = tmp_path / "isoforms.fasta"
        fasta.write_text(">PB.1.1|copyA\nACGT\n>PB.1.1|copyB\nACGT\n"   # same ID after cutting at '|'
                         ">PB.2.1 sample=1\nACGT\n>PB.2.1|x\nACGT\n"     # same ID after cutting at space and '|'
                         ">PB.3.1\nACGT\n>PB.3.1\nACGT\n"                # already identical in the input
                         ">PB.4.1|unique\nACGT\n")
        assert find_isoform_id_collisions(str(fasta)) == {
            "PB.1.1": ["PB.1.1|copyA", "PB.1.1|copyB"],
            "PB.2.1": ["PB.2.1", "PB.2.1|x"],
            "PB.3.1": ["PB.3.1", "PB.3.1"],
        }

    def test_collisions_fastq_gz(self, tmp_path):
        fastq = tmp_path / "reads.fastq.gz"
        with gzip.open(fastq, "wt") as f:
            f.write("@read1|a\nACGT\n+\nIIII\n@read1|b\nACGT\n+\nIIII\n@read2\nACGT\n+\nIIII\n")
        assert find_isoform_id_collisions(str(fastq)) == {"read1": ["read1|a", "read1|b"]}


class TestFilenameGetters:
    """Test suite for filename getter functions."""

    @pytest.fixture
    def sample_paths(self):
        return {
            'outdir': '/tmp',
            'prefix': 'test'
        }

    def test_get_corr_filenames(self, sample_paths):
        """Test get_corr_filenames returns correct paths."""
        expected_prefix = os.path.join(sample_paths['outdir'], sample_paths['prefix'])
        corrGTF, corrSAM, corrFASTA, corrORF, corrCDS_GTF_GFF = get_corr_filenames(**sample_paths)
        
        assert corrGTF == expected_prefix + "_corrected.gtf"
        assert corrSAM == expected_prefix + "_corrected.sam"
        assert corrFASTA == expected_prefix + "_corrected.fasta"
        assert corrORF == expected_prefix + "_corrected.faa"
        assert corrCDS_GTF_GFF == expected_prefix + "_corrected.cds.gff3"

    def test_get_isoform_hits_name(self, sample_paths):
        """Test get_isoform_hits_name returns correct path."""
        expected_prefix = os.path.join(sample_paths['outdir'], sample_paths['prefix'])
        isoform_hits_name = get_isoform_hits_name(**sample_paths)
        
        assert isoform_hits_name == expected_prefix + "_isoform_hits.txt"

    def test_get_class_junc_filenames(self, sample_paths):
        """Test get_class_junc_filenames returns correct paths."""
        expected_prefix = os.path.join(sample_paths['outdir'], sample_paths['prefix'])
        outputClassPath, outputJuncPath = get_class_junc_filenames(**sample_paths)
        
        assert outputClassPath == expected_prefix + "_classification.txt"
        assert outputJuncPath == expected_prefix + "_junctions.txt"

    def test_get_omitted_name(self, sample_paths):
        """Test get_omitted_name returns correct path."""
        expected_prefix = os.path.join(sample_paths['outdir'], sample_paths['prefix'])
        omitted_name = get_omitted_name(**sample_paths)
        
        assert omitted_name == expected_prefix + "_omitted_due_to_min_ref_len.txt"

    @pytest.mark.parametrize("outdir,prefix", [
        ("/var/log", "app"),
        ("/home/user/documents", "report"),
        (".", "test"),
        ("/tmp/my folder", "test file"),
    ])
    def test_all_functions_parametrized(self, outdir, prefix):
        """Test all filename getters with various path combinations."""
        expected_prefix = os.path.abspath(os.path.join(outdir, prefix))
        
        # Test get_corr_filenames
        corrGTF, corrSAM, corrFASTA, corrORF, corrCDS_GTF_GFF = get_corr_filenames(outdir, prefix)
        assert corrGTF == expected_prefix + "_corrected.gtf"
        assert corrSAM == expected_prefix + "_corrected.sam"
        assert corrFASTA == expected_prefix + "_corrected.fasta"
        assert corrORF == expected_prefix + "_corrected.faa"
        assert corrCDS_GTF_GFF == expected_prefix + "_corrected.cds.gff3"
        
        # Test get_isoform_hits_name
        isoform_hits_name = get_isoform_hits_name(outdir, prefix)
        assert isoform_hits_name == expected_prefix + "_isoform_hits.txt"
        
        # Test get_class_junc_filenames
        outputClassPath, outputJuncPath = get_class_junc_filenames(outdir, prefix)
        assert outputClassPath == expected_prefix + "_classification.txt"
        assert outputJuncPath == expected_prefix + "_junctions.txt"
        
        # Test get_omitted_name
        omitted_name = get_omitted_name(outdir, prefix)
        assert omitted_name == expected_prefix + "_omitted_due_to_min_ref_len.txt"

    def test_empty_prefix(self):
        """Test filename getters with empty prefix."""
        outdir = "/tmp"
        prefix = ""
        expected_prefix = os.path.abspath(os.path.join(outdir, prefix))
        
        # Test all functions with empty prefix
        corrGTF, corrSAM, corrFASTA, corrORF, corrCDS_GTF_GFF = get_corr_filenames(outdir, prefix)
        isoform_hits_name = get_isoform_hits_name(outdir, prefix)
        outputClassPath, outputJuncPath = get_class_junc_filenames(outdir, prefix)
        omitted_name = get_omitted_name(outdir, prefix)
        
        assert all(path.startswith(expected_prefix) for path in [corrGTF, corrSAM, corrFASTA, corrORF, corrCDS_GTF_GFF, isoform_hits_name, outputClassPath, outputJuncPath, omitted_name])


class TestProcessGtfLine:
    """Test suite for process_gtf_line function."""

    @pytest.fixture
    def genome_dict(self) -> Dict[str, str]:
        return {"chr1": "ATCG", "chr2": "GCTA"}

    @pytest.fixture
    def mock_corrGTF_out(self):
        return main_path + "/test/test_data/corrected.gtf"

    @pytest.fixture
    def mock_discard_gtf(self):
        return main_path + "/test/test_data/discard.gtf"

    @pytest.fixture
    def tester_logger(self):
        """Create a logger for testing."""
        logger = logging.getLogger("tester_logger")
        logger.setLevel(logging.INFO)
        return logger

    def test_comment_line(self, genome_dict, mock_corrGTF_out, mock_discard_gtf, tester_logger):
        """Test that comment lines are ignored."""
        try:
            os.remove(mock_corrGTF_out)
            os.remove(mock_discard_gtf)
        except FileNotFoundError:
             # Files may not exist from previous runs; it's safe to ignore if they are absent.
            pass
        line = "# This is a comment\n"
        result = process_gtf_line(line, genome_dict, mock_corrGTF_out, mock_discard_gtf, logger=tester_logger)
        assert result is None, "The result was not empty"
        assert not os.path.exists(mock_corrGTF_out), "The corrected GTF file was created"
        assert not os.path.exists(mock_discard_gtf), "The discarded GTF file was created"

    def test_malformed_line(self, genome_dict, mock_corrGTF_out, mock_discard_gtf, caplog, tester_logger):
        """Test that malformed lines are skipped with warning."""
        line = "chr1\tgene\n"
        process_gtf_line(line, genome_dict, mock_corrGTF_out, mock_discard_gtf, logger=tester_logger)
        assert "Skipping malformed GTF line" in caplog.text
        assert not os.path.exists(mock_corrGTF_out)
        assert not os.path.exists(mock_discard_gtf)

    def test_chromosome_not_in_genome(self, genome_dict, mock_corrGTF_out, mock_discard_gtf, caplog, tester_logger):
        """Test that lines with unknown chromosomes raise ValueError."""
        caplog.set_level(logging.ERROR)
        line = "chr3\tEnsembl\texon\t1\t1000\t.\t+\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        with pytest.raises(ValueError):
            process_gtf_line(line, genome_dict, mock_corrGTF_out, mock_discard_gtf, tester_logger)
        
        assert "GTF chromosome chr3 not found in genome reference file." in caplog.text

    def test_valid_transcript_line(self, genome_dict, mock_corrGTF_out, mock_discard_gtf):
        """Test that valid transcript lines are written to corrected GTF."""
        line = "chr1\tEnsembl\ttranscript\t1\t1000\t.\t+\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        
        with open(mock_corrGTF_out, "w") as f:
            process_gtf_line(line, genome_dict, f, mock_discard_gtf)
        f.close()
        with open(mock_corrGTF_out, "r") as f:
            assert f.read() == line
        assert not os.path.exists(mock_discard_gtf)
        os.remove(mock_corrGTF_out)

    def test_valid_exon_line(self, genome_dict, mock_corrGTF_out, mock_discard_gtf):
        """Test that valid exon lines are written to corrected GTF."""
        line = "chr2\tEnsembl\texon\t1\t1000\t.\t-\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        with open(mock_corrGTF_out, "w") as f:
            process_gtf_line(line, genome_dict, f, mock_discard_gtf)
        f.close()
        with open(mock_corrGTF_out, "r") as f:
            assert f.read() == line
        assert not os.path.exists(mock_discard_gtf)
        os.remove(mock_corrGTF_out)

    def test_unknown_strand(self, genome_dict, mock_corrGTF_out, mock_discard_gtf, caplog, tester_logger):
        """Test that lines with unknown strand are written to discard GTF."""
        if os.path.exists(mock_discard_gtf):
            os.remove(mock_discard_gtf)
        if os.path.exists(mock_corrGTF_out):
            os.remove(mock_corrGTF_out)

        line = "chr1\tEnsembl\texon\t1\t1000\t.\t.\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        with open(mock_discard_gtf, "w") as f:
            process_gtf_line(line, genome_dict, mock_corrGTF_out, f, logger=tester_logger)
            
        assert "Discarding unknown strand feature" in caplog.text
        assert not os.path.exists(mock_corrGTF_out)
        with open(mock_discard_gtf, "r") as f:
            assert f.read() == line
        os.remove(mock_discard_gtf)

    def test_non_transcript_exon_line(self, genome_dict, mock_corrGTF_out, mock_discard_gtf):
        """Test that non-transcript/exon lines are ignored."""
        if os.path.exists(mock_discard_gtf):
            os.remove(mock_discard_gtf)
        if os.path.exists(mock_corrGTF_out):
            os.remove(mock_corrGTF_out)

        line = "chr1\tEnsembl\tgene\t1\t1000\t.\t+\t.\tgene_id \"ENSG00000223972\";\n"
        process_gtf_line(line, genome_dict, mock_corrGTF_out, mock_discard_gtf)
        assert not os.path.exists(mock_corrGTF_out)
        assert not os.path.exists(mock_discard_gtf)

    @pytest.mark.parametrize("original_feature,expected_feature", [
        ("mRNA", "transcript"),
        ("match", "transcript"),
        ("cDNA_match", "transcript"),
        ("match_part", "exon"),
        ("CDS", "CDS")
    ])
    def test_gff3_feature_type_conversions(self, genome_dict, mock_corrGTF_out, mock_discard_gtf, original_feature, expected_feature):
        """Test that GFF3 specific feature types are properly converted to GTF standard types."""
        if os.path.exists(mock_discard_gtf):
            os.remove(mock_discard_gtf)
        if os.path.exists(mock_corrGTF_out):
            os.remove(mock_corrGTF_out)

        line = f"chr1\tEnsembl\t{original_feature}\t1\t1000\t.\t+\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        expected_line = f"chr1\tEnsembl\t{expected_feature}\t1\t1000\t.\t+\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        
        with open(mock_corrGTF_out, "w") as f, open(mock_discard_gtf, "w") as f_discard:
            process_gtf_line(line, genome_dict, f, f_discard)
            
        with open(mock_corrGTF_out, "r") as f:
            assert f.read() == expected_line
            
        with open(mock_discard_gtf, "r") as f_discard:
            assert f_discard.read() == ""
        os.remove(mock_corrGTF_out)
        os.remove(mock_discard_gtf)

    def test_adding_lines_to_file(self, genome_dict, mock_corrGTF_out, mock_discard_gtf):
        """Test that multiple valid lines are correctly written."""
        line1 = "chr1\tEnsembl\ttranscript\t1\t1000\t.\t+\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        line2 = "chr2\tEnsembl\texon\t1\t1000\t.\t-\t.\tgene_id \"ENSG00000223972\"; transcript_id \"ENST00000456328\";\n"
        with open(mock_corrGTF_out, "w") as f:
            process_gtf_line(line1, genome_dict, f, mock_discard_gtf)
            process_gtf_line(line2, genome_dict, f, mock_discard_gtf)
        f.close()
        with open(mock_corrGTF_out, "r") as f:
            assert f.read() == line1 + line2
        assert not os.path.exists(mock_discard_gtf)
        os.remove(mock_corrGTF_out)
