import pytest, sys, os
from unittest.mock import mock_open, patch,MagicMock
from bx.intervals import Interval # type: ignore
from collections import defaultdict

# If the path to where the main sqanti3 directory is not in the system path, our modules wont be loaded
main_path=os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)
from src.qc_classes import genePredReader, genePredRecord, myQueryTranscripts, myQueryProteins, CAGEPeak, PolyAPeak


@pytest.fixture
def mock_file():
    mock = mock_open(read_data="mocked line\n")
    with patch("builtins.open", mock):
        yield mock


### genePredReader tests ###
def test_genePredReader_initialization(mock_file):
    filename = "test_file.txt"
    reader = genePredReader(filename)
    mock_file.assert_called_once_with(filename)
    assert reader.f is not None

def test_genePredReader_iter(mock_file):
    filename = "test_file.txt"
    reader = genePredReader(filename)
    assert iter(reader) is reader

def test_genePredReader_next_valid_line(mock_file):
    filename = "test_file.txt"
    with patch("src.qc_classes.genePredRecord.from_line") as mock_from_line:
        mock_from_line.return_value = MagicMock(name="genePredRecord")
        mock_file.return_value.read.return_value = "mocked line\n"
        
        reader = genePredReader(filename)
        next_item = next(reader)
        mock_from_line.assert_called_once_with("mocked line")
        assert isinstance(next_item, MagicMock)

def test_genePredReader_next_end_of_file(mock_file):
    filename = "test_file.txt"
    mock_file.return_value.readline.return_value = ""
    reader = genePredReader(filename)
    with pytest.raises(StopIteration):
        next(reader)

def test_genePredReader_multiple_lines(mock_file):
    filename = "test_file.txt"
    mock_file.return_value.readline.side_effect = ["mocked line 1\n", "mocked line 2\n", ""]
    with patch("src.qc_classes.genePredRecord.from_line") as mock_from_line:
        mock_from_line.return_value = MagicMock(name="genePredRecord")
        
        reader = genePredReader(filename)
        item1 = next(reader)
        mock_from_line.assert_called_with("mocked line 1")
        
        item2 = next(reader)
        mock_from_line.assert_called_with("mocked line 2")
        
        with pytest.raises(StopIteration):
            next(reader)

def test_genePredReader_file_not_found():
    filename = "nonexistent_file.txt"
    with pytest.raises(FileNotFoundError):
        reader = genePredReader(filename)

 ### genePredRecord tests ###
def test_genePredRecord_initialization():
    record = genePredRecord(
        id="gene1",
        chrom="chr1",
        strand="+",
        txStart=100,
        txEnd=200,
        cdsStart=120,
        cdsEnd=180,
        exonCount=2,
        exonStarts=[100, 150],
        exonEnds=[120, 200]
    )

    assert record.id == "gene1"
    assert record.chrom == "chr1"
    assert record.strand == "+"
    assert record.txStart == 100
    assert record.txEnd == 200
    assert record.cdsStart == 120
    assert record.cdsEnd == 180
    assert record.exonCount == 2
    assert record.exonStarts == [100, 150]
    assert record.exonEnds == [120, 200]
    assert record.length == 70  # 120-100 + 200-150
    assert len(record.exons) == 2
    assert isinstance(record.exons[0], Interval)
    assert record.junctions == [(120, 150)]

def test_genePredRecord_segments():
    record = genePredRecord(
        id="gene1",
        chrom="chr1",
        strand="+",
        txStart=100,
        txEnd=200,
        cdsStart=120,
        cdsEnd=180,
        exonCount=2,
        exonStarts=[100, 150],
        exonEnds=[120, 200]
    )

    segments = record.segments
    assert len(segments) == 2
    assert isinstance(segments[0], Interval)
    assert segments[0].start == 100
    assert segments[0].end == 120
    assert segments[1].start == 150
    assert segments[1].end == 200

def test_genePredRecord_from_line():
    line = "gene1\tchr1\t+\t100\t200\t120\t180\t2\t100,150,\t120,200,\t.\tGene1"
    
    record = genePredRecord.from_line(line)

    assert record.id == "gene1"
    assert record.chrom == "chr1"
    assert record.strand == "+"
    assert record.txStart == 100
    assert record.txEnd == 200
    assert record.cdsStart == 120
    assert record.cdsEnd == 180
    assert record.exonCount == 2
    assert record.exonStarts == [100, 150]
    assert record.exonEnds == [120, 200]
    assert record.gene == "Gene1"

from Bio import SeqRecord

def test_genePredRecord_get_splice_site():
    # Create a mock genome dictionary with a sequence
    genome_dict = {
        "chr1": SeqRecord.SeqRecord(seq="AGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC")
    }
    record = genePredRecord(
        id="gene1",
        chrom="chr1",
        strand="+",
        txStart=10,
        txEnd=20,
        cdsStart=12,
        cdsEnd=18,
        exonCount=2,
        exonStarts=[10, 15],
        exonEnds=[12, 20]
    )

    # Test the splice site for the first junction (index 0)
    splice_site = record.get_splice_site(genome_dict, 0)
    assert splice_site == "AGGC"

## ERROR CASES

# Init methods
def test_genePredRecord_negative_exonCount():
    with pytest.raises(ValueError, match="Exon count must be a positive integer."):
        genePredRecord("gene1", "chr1", "+", 100, 200, 50, 150, -1, [100, 150], [200, 250])

def test_genePredRecord_exon_start_after_end():
    with pytest.raises(ValueError):
        genePredRecord("gene1", "chr1", "+", 100, 200, 50, 150, 2, [200, 150], [250, 300])

def test_genePredRecord_exon_count_mismatch():
    with pytest.raises(ValueError):
        genePredRecord("gene1", "chr1", "+", 100, 200, 50, 150, 2, [100], [200, 250])

def test_genePredRecord_transcript_exons_mismatch():
    with pytest.raises(ValueError):  # Chromosome 'chr2' does not exist in genome_dict
        genePredRecord("gene1", "chr2", "+", 100, 200, 50, 150, 2, [100, 150], [200, 250])

# get_splice_site
def test_genePredRecord_get_splice_site_invalid_index():
    gene_pred = genePredRecord("gene1", "chr1", "+", 100, 250, 50, 150, 2, [100, 150], [200, 250])
    genome_dict = {"chr1": MagicMock(seq="ATGC" * 100)}  # Mock a genome sequence
    with pytest.raises(AssertionError):  # Junction index out of range
        gene_pred.get_splice_site(genome_dict, 2)

def test_genePredRecord_get_splice_site_chrom_not_found():
    gene_pred = genePredRecord("gene1", "chr2", "+", 100, 250, 50, 150, 2, [100, 150], [200, 250])
    genome_dict = {"chr1": MagicMock(seq="ATGC" * 100)}  # Mock a genome sequence for chr1
    with pytest.raises(KeyError):  # Chromosome 'chr2' does not exist in genome_dict
        gene_pred.get_splice_site(genome_dict, 0)

### myQueryTranscript tests ###
## Class creation tests

def test_myQueryTranscripts_init():
    obj = myQueryTranscripts(
        isoform="transcript1",
        diff_to_TSS=10,
        diff_to_TTS=20,
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1", "gene2"],
        transcripts=["transcript1"],
        chrom="chr1",
        strand="+"
    )

    assert obj.isoform == "transcript1"
    assert obj.diff_to_TSS == 10
    assert obj.diff_to_TTS == 20
    assert obj.exons == 3
    assert obj.length == 1000
    assert obj.structural_category == "full-length"
    assert obj.genes == ["gene1", "gene2"]
    assert obj.transcripts == ["transcript1"]
    assert obj.chrom == "chr1"
    assert obj.strand == "+"


def test_get_total_diff():
    obj = myQueryTranscripts(isoform="transcript1", diff_to_TSS=10, diff_to_TTS=-20, exons=3, length=1000, structural_category="full-length")
    assert obj.get_total_diff() == 30


def test_update():
    obj = myQueryTranscripts(isoform="transcript1", diff_to_TSS=10, diff_to_TTS=20, exons=3, length=1000, structural_category="full-length")
    obj.update({
        "transcripts":["ref_trans1"],
        "genes":["gene1"],
        "diff_to_TSS":5,
        "diff_to_TTS":15,
        "ref_length":900,
        "ref_exons":2
    }
    )

    assert obj.transcripts == ["ref_trans1"]
    assert obj.genes == ["gene1"]
    assert obj.diff_to_TSS == 5
    assert obj.diff_to_TTS == 15
    assert obj.ref_length == 900
    assert obj.ref_exons == 2

def test_geneName_single():
    obj = myQueryTranscripts(
        isoform="transcript1",
        diff_to_TSS=10,
        diff_to_TTS=20,
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1"]
    )
    assert obj.geneName() == "gene1"

def test_geneName_multi():
    obj = myQueryTranscripts(
        isoform="transcript1",
        diff_to_TSS=10,
        diff_to_TTS=20,
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1", "gene2", "gene1"]
    )
    assert obj.geneName() == "gene1_gene2"


def test_ratioExp():
    obj = myQueryTranscripts(
        isoform="transcript1",
        diff_to_TSS=10,
        diff_to_TTS=20,
        exons=3,
        length=1000,
        structural_category="full-length",
        iso_exp=10,
        gene_exp=50
    )
    assert obj.ratioExp() == 0.2

    obj.gene_exp = 0
    assert obj.ratioExp() == None


def test_CDSlen():
    obj = myQueryTranscripts(
        isoform="transcript1",
        diff_to_TSS=10,
        diff_to_TTS=20,
        CDS_genomic_start=100,
        CDS_genomic_end=300,
        exons=3,
        length=1000,
        structural_category="full-length",
        CDS_start=100,
        CDS_end=300,
        coding="coding"
    )
    assert obj.get_orf_size() == 201

    obj.coding = "non_coding"
    assert obj.get_orf_size() == None


def test_as_dict():
    obj = myQueryTranscripts(
        isoform="transcript1",
        diff_to_TSS=10,
        diff_to_TTS=20,
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1", "gene2"],
        transcripts=["transcript1"],
        chrom="chr1",
        strand="+",
        iso_exp=10,
        gene_exp=50
    )
    d = obj.as_dict()

    assert d["isoform"] == "transcript1"
    assert d["chrom"] == "chr1"
    assert d["strand"] == "+"
    assert d["length"] == 1000
    assert d["exons"] == 3
    assert d["associated_gene"] == "gene1_gene2"
    assert d["ratio_exp"] == 0.2


def test_as_dict_single_sample_FL():
    """Test as_dict with single-sample FL count"""
    obj = myQueryTranscripts(
        isoform="transcript1",
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1"],
        transcripts=["transcript1"],
        FL=100
    )
    d = obj.as_dict()
    
    # Single sample: FL should be the value, no FL.{sample} columns
    assert d["FL"] == 100
    assert not any(key.startswith("FL.") for key in d.keys())


def test_as_dict_multi_sample_FL():
    """Test as_dict with multi-sample FL counts"""
    obj = myQueryTranscripts(
        isoform="transcript1",
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1"],
        transcripts=["transcript1"],
        FL_dict={"BioSample_1": 3, "BioSample_2": 5, "BioSample_3": 2}
    )
    d = obj.as_dict()
    
    # Multi-sample: should have FL.{sample} columns and FL as sum
    assert d["FL.BioSample_1"] == 3
    assert d["FL.BioSample_2"] == 5
    assert d["FL.BioSample_3"] == 2
    assert d["FL"] == 10  # sum of all samples
    assert "FL_dict" not in d  # FL_dict should be removed


def test_as_dict_multi_sample_FL_empty():
    """Test as_dict with empty FL_dict"""
    obj = myQueryTranscripts(
        isoform="transcript1",
        exons=3,
        length=1000,
        structural_category="full-length",
        genes=["gene1"],
        transcripts=["transcript1"]
    )
    d = obj.as_dict()
    
    # Empty FL_dict: FL should be "NA" (from None conversion)
    assert d["FL"] == "NA"
    assert not any(key.startswith("FL.") for key in d.keys())


## ERROR cases
def test_invalid_data_types():
    with pytest.raises(TypeError):
        myQueryTranscripts(
            isoform=123
        )

def test_empty_required_fields():
    with pytest.raises(ValueError):
        myQueryTranscripts(
            isoform="",  # Empty id
            diff_to_TSS=10,
            diff_to_TTS=20,
            exons=3,
            length=1000,
            structural_category="full-length"
        )

## TODO: Check if this depends on the strand
def test_invalid_CDS():
    with pytest.raises(ValueError):
        obj = myQueryTranscripts(
            isoform="transcript1",
            diff_to_TSS=10,
            diff_to_TTS=20,
            exons=3,
            length=1000,
            strand="+",
            structural_category="full-length",
            CDS_start=300,
            CDS_end=100,
            coding="coding"
        )

### myQueryProteins ###


def test_myQueryProteins_validate_input():
    with pytest.raises(ValueError):
        myQueryProteins(cds_start=-1, cds_end=100, protein_length=99)  # Negative CDS start

    with pytest.raises(ValueError):
        myQueryProteins(cds_start=100, cds_end=50, protein_length=49)  # CDS end < CDS start

    with pytest.raises(ValueError):
        myQueryProteins(cds_start=1, cds_end=100, protein_length=-50)  # Negative ORF length

    obj = myQueryProteins(cds_start=1, cds_end=100, protein_length=100)
    assert obj.cds_start == 1
    assert obj.cds_end == 100
    assert obj.cds_length == 100

### CAGEPeak ###


# Mock data for testing
@pytest.fixture
def mock_bed_file():
    return f"{sys.path[0]}/test/test_data/bedfiles/mock_peaks.bed"

# Tests for CAGEPeak
def test_cagepeak_init(mock_bed_file):
    cage = CAGEPeak(mock_bed_file)
    assert isinstance(cage.cage_peaks, defaultdict)
    assert (("chr1", "+") in cage.cage_peaks)
    #assert len(cage.cage_peaks[("chr1", "+")]) == 2

def test_cagepeak_find(mock_bed_file):
    cage = CAGEPeak(mock_bed_file)
    assert cage.find("chr1", "+", 17) == ("TRUE", 0)  # Query within peak in TSS
    assert cage.find("chr1", "+", 20) == ("TRUE", -3)  # Within peak but downstream TSS
    assert cage.find("chr1", "+", 14) == ("TRUE", +3)  # Within peak but upstream TSS (degradation)
    assert cage.find("chr1", "+", 8) == ("FALSE","NA")  # Outside peak uptream of TSS
    assert cage.find("chr1", "+", 25) == ("FALSE", -8)  # Outside peak downstream of TSS
    assert cage.find("chr1", "-", 17) == ("FALSE", -15)  # Inside peak but on opposite strand (close to another TSS)
    assert cage.find("chr1","+",105) == ("FALSE",-59) # This is to check that it is chromosme specific
    assert cage.find("chr2","+",201) == ("FALSE",-1) # Cage peak with size 1
    assert cage.find("chr2","+",200) == ("TRUE",0) # Cage peak with size 1
    assert cage.find("chr2","-",200) == ("FALSE",-1) # Cage peak with size 1
    assert cage.find("chr2","-",200001) == ("FALSE","NA") # Cage peak with size 1


def test_cagepeak_invalid_file():
    with pytest.raises(FileNotFoundError):
        CAGEPeak("non_existent_file.bed")

# Tests for PolyAPeak
def test_polyapeak_init(mock_bed_file):
    polya = PolyAPeak(mock_bed_file)
    assert isinstance(polya.polya_peaks, defaultdict)
    assert (("chr1", "+") in polya.polya_peaks)

def test_polyapeak_find(mock_bed_file):
    polya = PolyAPeak(mock_bed_file)
    assert polya.find("chr1", "+", 13) == ("TRUE", 0)  # Query within peak in 5'
    assert polya.find("chr1", "+", 16) == ("TRUE", -3)  # Within peak but donwstream 5'
    assert polya.find("chr1", "+", 8) == ("FALSE",5)  # Outside peak upstream of TSS
    assert polya.find("chr1", "+", 25) == ("FALSE", -12)  # Outside peak downstream of TSS
    assert polya.find("chr1", "-", 17) == ("FALSE", -25)  # Inside peak but on opposite strand (close to another TSS)
    assert polya.find("chr1","+",105) == ("FALSE",-64) # This is to check that it is chromosme specific

def test_polyapeak_invalid_file():
    with pytest.raises(FileNotFoundError):
        PolyAPeak("non_existent_file.bed")

# # Additional edge case tests
def test_cagepeak_empty_bed_file(tmp_path):
    empty_file = tmp_path / "empty.bed"
    empty_file.write_text("")
    cage = CAGEPeak(str(empty_file))
    assert len(cage.cage_peaks) == 0

def test_polyapeak_empty_bed_file(tmp_path):
    empty_file = tmp_path / "empty.bed"
    empty_file.write_text("")
    polya = PolyAPeak(str(empty_file))
    assert len(polya.polya_peaks) == 0


### prevalence tests ###
# prevalence and prevalence_<group> are computed by full_length_quantification()
# (see test_qc_computations.py); as_dict() only reports them.


def _transcript_with_counts(fl_dict):
    """Build a minimal transcript carrying a multi-sample FL count dict."""
    obj = myQueryTranscripts(
        isoform="transcript1",
        length=1000,
        exons=3,
        structural_category="full-splice_match",
        genes=["gene1"],
        transcripts=["transcript1"],
    )
    obj.FL_dict = fl_dict
    return obj


def test_multi_sample_fl_columns():
    """Each sample gets an FL.<sample> column and FL is the sum over samples."""
    d = _transcript_with_counts({"s1": 10, "s2": 0, "s3": 5.5}).as_dict()
    assert (d["FL.s1"], d["FL.s2"], d["FL.s3"]) == (10, 0, 5.5)
    assert d["FL"] == 15.5


def test_prevalence_is_reported():
    obj = _transcript_with_counts({"s1": 10, "s2": 0, "s3": 5})
    obj.prevalence = 2
    assert obj.as_dict()["prevalence"] == 2


def test_is_expressed():
    """0 means any count above 0; any other value is a minimum count, inclusive."""
    from src.utils import is_expressed
    assert [is_expressed(c, 0) for c in (0, 0.01, 1)] == [False, True, True]
    assert [is_expressed(c, 0.5) for c in (0.4, 0.5, 2)] == [False, True, True]


def test_prevalence_absent_without_fl_counts():
    """Without --fl_count there is no FL_dict, so prevalence reports NA.

    This is the default path for most users, who do not supply abundances.
    The column must not break the classification table.
    """
    obj = myQueryTranscripts(
        isoform="transcript1",
        length=1000,
        exons=3,
        structural_category="full-splice_match",
        genes=["gene1"],
        transcripts=["transcript1"],
    )
    assert obj.as_dict()["prevalence"] == "NA"


def test_group_prevalence_columns():
    """Each entry of prevalence_dict becomes a prevalence_<group> column."""
    obj = _transcript_with_counts({"K1": 3, "B1": 0})
    obj.prevalence = 1
    obj.prevalence_dict = {"K": 1, "B": 0}
    d = obj.as_dict()
    assert (d["prevalence"], d["prevalence_K"], d["prevalence_B"]) == (1, 1, 0)
    assert "prevalence_dict" not in d


def test_group_prevalence_absent_without_design():
    d = _transcript_with_counts({"K1": 3, "B1": 2}).as_dict()
    assert not [k for k in d if k.startswith("prevalence_")]


def test_fresh_copy_has_its_own_containers():
    hit = myQueryTranscripts(isoform="PB.1", chrom="chr1", strand="+", subcategory="no_subcategory")
    copy_hit = hit.fresh_copy()
    copy_hit.AS_genes.add("G1")
    copy_hit.associated_gene.append("G1")
    copy_hit.FL_dict["s1"] = 3
    assert hit.AS_genes == set() and hit.associated_gene == [] and hit.FL_dict == {}
    assert copy_hit == myQueryTranscripts(isoform="PB.1", chrom="chr1", strand="+",
                                          subcategory="no_subcategory", AS_genes={"G1"},
                                          associated_gene=["G1"], FL_dict={"s1": 3})
