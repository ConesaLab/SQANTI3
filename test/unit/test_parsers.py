import logging
import re
import sys,os,pytest
from unittest.mock import mock_open, patch
from Bio import SeqIO

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), '../..'))
sys.path.insert(0, main_path)
from src.parsers import extract_variables, isoforms_parser, parse_corrORF, parse_TD2, reference_parser, parse_counts
from src.parsers import IndexedGenome, find_reference_cache, read_genome, reference_cache_paths
from src.parsers import (CachedReference, InMemoryReference, build_reference_dicts, chromosome_reference,
                         genepred_chromosome_offsets, isoforms_of_chromosome, reference_by_chromosome,
                         reference_sections)
from src.qc_classes import genePredRecord
import shutil, random
from bx.intervals.intersection import IntervalTree

class TestReferenceParser:
    @pytest.fixture
    def reference_parser_input(self):
        data = {
            "gtf": os.path.join(main_path, "test/test_data/reference/test_reference.gtf"),
            "outdir": os.path.join(main_path, "test/test_data"),
            "prefix": "test",
            "genome_dict": {"chr22": "Sequence"},
            "gene_name": False,
            "isoAnnot": False
        }
        return data
    
    @pytest.fixture
    def tester_logger(self):
        # Define a logger for testing
        logger = logging.getLogger("tester_logger")
        logger.setLevel(logging.INFO)
        # Return the logger
        return logger

    def test_reference_parser_genePred(self, reference_parser_input):
        # Test if the genePred file is created
        genePred_annot = os.path.join(main_path,reference_parser_input["outdir"],
                                      f"refAnnotation_{reference_parser_input['prefix']}.genePred")
        if os.path.exists(genePred_annot):
            print(f"Removing {genePred_annot}")
            os.remove(genePred_annot)
        reference_parser(*list(reference_parser_input.values()))
        assert os.path.exists(genePred_annot)

    def test_reference_parser_genePred_found(self, reference_parser_input, caplog, tester_logger):
        # Test if the genePred file is detected
        genePred_annot = os.path.join(main_path, reference_parser_input["outdir"],
                                       f"refAnnotation_{reference_parser_input['prefix']}.genePred")
        # Without a reference cache, the genePred left in the output folder is used
        for cache in reference_cache_paths(reference_parser_input["gtf"], reference_parser_input["outdir"]):
            if os.path.exists(cache):
                os.remove(cache)
        reference_parser(*list(reference_parser_input.values()), logger=tester_logger)
        # Capture the printed output    # Check if the specific print statement is in stdout
        assert f"{genePred_annot} already exists. Using it." in caplog.text
        assert os.path.exists(genePred_annot)

    def test_reference_parser_notInGenome(self, reference_parser_input, caplog, tester_logger):
        reference_parser_input["genome_dict"] = {"chr21": "Sequence"}
        reference_parser(*list(reference_parser_input.values()), logger=tester_logger)
        # Check for the warning message in stderr
        expected_warning = "Reference annotation contains chromosomes not in genome:"
        caplog.set_level(logging.WARNING)
        assert expected_warning in caplog.text

    def test_reference_parser_correctOutput_length(self, reference_parser_input):
        refs_1exon_by_chr, refs_exons_by_chr, junctions_by_chr, junctions_by_gene, start_ends_by_gene = reference_parser(*list(reference_parser_input.values()))
        # Check if the output is correct
        assert len(refs_1exon_by_chr.keys()) == 1
        assert len(refs_1exon_by_chr["chr22"].find(0,50000000)) == 486
        assert len(refs_exons_by_chr["chr22"].find(0,50000000)) == 1824
        assert len(junctions_by_chr["chr22"]) == 4
        assert len(junctions_by_gene.keys()) == 913
        assert len(start_ends_by_gene) == 1388

    def test_reference_parser_correct1exon(self, reference_parser_input):
        refs_1exon_by_chr, _, _, _, _ = reference_parser(*list(reference_parser_input.values()))
        # Check if the output is correct
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].id == "ENST00000615943.1"
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].chrom == "chr22"
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].strand == "-"
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].txStart == 10736170
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].txEnd == 10736283
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].cdsStart == 10736283
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].cdsEnd == 10736283
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].exonCount == 1
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].exonStarts == [10736170]
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].exonEnds == [10736283]
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].gene == "ENSG00000277248.1"
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].length == 113
        assert refs_1exon_by_chr["chr22"].find(0,50000000)[0].junctions == []

    def test_reference_parser_correctExons(self, reference_parser_input):
        _, refs_exons_by_chr, _, _, _ = reference_parser(*list(reference_parser_input.values()))
        # Check if the output is correct
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].id == "ENST00000635667.1"
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].chrom == "chr22"
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].strand == "-"
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].txStart == 10939387
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].txEnd == 10961338
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].cdsStart == 10961338
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].cdsEnd == 10961338
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].exonCount == 9
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].exonStarts == [10939387, 10940596, 10941690, 10944966, 10947303, 10949211, 10950048, 10959066, 10961282]
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].exonEnds == [10939423, 10940707, 10941780, 10945053, 10947418, 10949269, 10950174, 10959136, 10961338] 
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].gene == "ENSG00000283047.1"
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].length == 749
        assert refs_exons_by_chr["chr22"].find(0,50000000)[0].junctions == [(10939423, 10940596), (10940707, 10941690), (10941780, 10944966), (10945053, 10947303), (10947418, 10949211), (10949269, 10950048), (10950174, 10959066), (10959136, 10961282)]

    def test_reference_parser_correctJunctionsChr(self, reference_parser_input):
        _, _, junctions_by_chr, _, _ = reference_parser(*list(reference_parser_input.values()))
        assert len(junctions_by_chr["chr22"]) == 4
        assert len(junctions_by_chr["chr22"]["donors"]) == 5550
        assert junctions_by_chr["chr22"]["donors"][0] == 10939423
        assert len(junctions_by_chr["chr22"]["acceptors"]) == 5576
        assert junctions_by_chr["chr22"]["acceptors"][0] == 10940596
        assert junctions_by_chr["chr22"]["da_pairs"]['+'][0] == (11066515, 11067984)
        assert junctions_by_chr["chr22"]["da_pairs"]['-'][0] == (10939423, 10940596)

    def test_reference_parserc_correctJunctionsGene(self, reference_parser_input):
        _, _, _, junctions_by_gene, _ = reference_parser(*list(reference_parser_input.values()))
        assert len(junctions_by_gene.keys()) == 913
        assert len(junctions_by_gene["ENSG00000206195.11"]) == 11
        assert (15791152, 15815475) in junctions_by_gene["ENSG00000206195.11"]

    def test_reference_parser_correctStartEnds(self, reference_parser_input):
        _, _, _, _, start_ends_by_gene = reference_parser(*list(reference_parser_input.values()))
        assert len(start_ends_by_gene) == 1388
        assert start_ends_by_gene["ENSG00000206195.11"]["begin"] == {15784958, 15784962, 15784976, 15784991, 15787699}
        assert start_ends_by_gene["ENSG00000206195.11"]["end"] == {15829984, 15827434, 15790573, 15791387, 15827708}


class TestReferenceCache:
    """The parsed reference is cached next to the GTF and reused by later runs."""

    @pytest.fixture
    def gtf_copy(self, tmp_path):
        gtf_dir = tmp_path / "ref"
        gtf_dir.mkdir()
        gtf = gtf_dir / "test_reference.gtf"
        shutil.copy(os.path.join(main_path, "test/test_data/reference/test_reference.gtf"), gtf)
        out_dir = tmp_path / "out"
        (out_dir / "logs").mkdir(parents=True)
        return str(gtf), str(out_dir)

    @staticmethod
    def summary(reference):
        refs_1exon, refs_exons, junctions_by_chr, junctions_by_gene, start_ends = reference
        trees = [(chrom, [(r.id, r.txStart, r.exonStarts, r.exonEnds, r.gene) for r in tree.find(0, 10**9)])
                 for refs in (refs_1exon, refs_exons) for chrom, tree in sorted(refs.items())]
        junctions = {chrom: {key: value for key, value in content.items() if key != 'da_tree'}
                     for chrom, content in junctions_by_chr.items()}
        da_trees = {chrom: content['da_tree'].find(0, 10**9) for chrom, content in junctions_by_chr.items()}
        return trees, junctions, da_trees, junctions_by_gene, start_ends

    def test_second_parse_reads_the_cache(self, gtf_copy, caplog):
        gtf, out_dir = gtf_copy
        first = reference_parser(gtf, out_dir, "a", ["chr22"])
        assert os.path.exists(gtf + ".sqanti3_cache")
        caplog.set_level(logging.INFO)
        second = reference_parser(gtf, out_dir, "b", ["chr22"])
        assert "read from its cache" in caplog.text
        assert self.summary(first) == self.summary(second)
        # The genePred output is written from the cache too
        with open(os.path.join(out_dir, "refAnnotation_a.genePred")) as a, \
                open(os.path.join(out_dir, "refAnnotation_b.genePred")) as b:
            assert a.read() == b.read()

    def test_cache_not_used_for_a_changed_gtf_or_other_options(self, gtf_copy):
        gtf, out_dir = gtf_copy
        reference_parser(gtf, out_dir, "a", ["chr22"])
        assert find_reference_cache(gtf, out_dir) is not None
        assert find_reference_cache(gtf, out_dir, gene_name=True) is None
        with open(gtf, "a") as handle:
            handle.write("#\n")
        assert find_reference_cache(gtf, out_dir) is None

    @pytest.mark.skipif(hasattr(os, "geteuid") and os.geteuid() == 0, reason="root can write anywhere")
    def test_cache_goes_to_out_dir_when_the_gtf_folder_is_read_only(self, gtf_copy):
        gtf, out_dir = gtf_copy
        os.chmod(os.path.dirname(gtf), 0o555)
        try:
            reference_parser(gtf, out_dir, "a", ["chr22"])
        finally:
            os.chmod(os.path.dirname(gtf), 0o755)
        assert not os.path.exists(gtf + ".sqanti3_cache")
        assert find_reference_cache(gtf, out_dir) == os.path.join(out_dir, "test_reference.gtf.sqanti3_cache")


class TestReferenceByChromosome:
    """Each chromosome of the reference, read alone, gives the structures of the whole parse."""

    @staticmethod
    def part_of(reference, chrom):
        """The whole-reference structures of one chromosome and its genes, with set orders."""
        refs_1exon, refs_exons, junctions_by_chr, junctions_by_gene, start_ends = reference
        trees = [[(r.id, r.txStart, r.exonStarts, r.exonEnds, r.gene) for r in refs[chrom].find(0, 10**9)]
                 if chrom in refs else None for refs in (refs_1exon, refs_exons)]
        junctions = ({key: value for key, value in junctions_by_chr[chrom].items() if key != 'da_tree'},
                     junctions_by_chr[chrom]['da_tree'].find(0, 10**9)) if chrom in junctions_by_chr else None
        genes = {r[4] for tree in trees if tree for r in tree}
        gene_junctions = {gene: list(junctions_by_gene[gene]) for gene in genes if gene in junctions_by_gene}
        gene_ends = {gene: (list(start_ends[gene]['begin']), list(start_ends[gene]['end'])) for gene in genes}
        return trees, junctions, gene_junctions, gene_ends

    def test_cache_sections_match_the_whole_reference(self, tmp_path):
        gtf = tmp_path / "test_reference.gtf"
        shutil.copy(os.path.join(main_path, "test/test_data/reference/test_reference.gtf"), gtf)
        (tmp_path / "logs").mkdir()
        whole = reference_parser(str(gtf), str(tmp_path), "a", ["chr22"])
        by_chrom = reference_by_chromosome(str(gtf), str(tmp_path), "b", ["chr22"])
        assert isinstance(by_chrom, CachedReference)
        assert by_chrom.chromosomes == ["chr22"]
        assert self.part_of(by_chrom.load("chr22"), "chr22") == self.part_of(whole, "chr22")
        assert by_chrom.load("chrNone") == ({}, {}, {}, {}, {})
        with open(tmp_path / "refAnnotation_a.genePred") as a, open(tmp_path / "refAnnotation_b.genePred") as b:
            assert a.read() == b.read()

    def test_gene_on_two_chromosomes(self):
        lines = ["t1\tchrA\t+\t100\t500\t100\t100\t2\t100,300,\t200,500,\t0\tG",
                 "t2\tchrB\t+\t1000\t1900\t1000\t1000\t3\t1000,1300,1700,\t1200,1500,1900,\t0\tG",
                 "t3\tchrB\t-\t50\t80\t50\t50\t1\t50,\t80,\t0\tH",
                 "t4\tchrA\t+\t90\t500\t90\t90\t2\t90,300,\t200,500,\t0\tG"]
        records = [genePredRecord.from_line(line) for line in lines]
        whole = build_reference_dicts(records)
        sections = reference_sections(records)
        in_memory = InMemoryReference(records)
        assert list(sections) == in_memory.chromosomes == ["chrA", "chrB"]
        for chrom in ("chrA", "chrB"):
            expected = self.part_of(whole, chrom)
            assert self.part_of(chromosome_reference(chrom, sections[chrom]), chrom) == expected
            assert self.part_of(in_memory.load(chrom), chrom) == expected
        # The junctions and ends of G come from both chromosomes
        assert len(chromosome_reference("chrA", sections["chrA"])[3]["G"]) == 3
        assert chromosome_reference("chrB", sections["chrB"])[4]["G"]["begin"] == {90, 100, 1000}

    def test_query_read_by_chromosome(self, tmp_path):
        genepred = tmp_path / "query.genePred"
        genepred.write_text("q1\tchr2\t+\t500\t600\t500\t500\t1\t500,\t600,\n"
                            "q2\tchr1\t+\t300\t400\t300\t300\t1\t300,\t400,\n"
                            "q3\tchr2\t-\t100\t200\t100\t100\t1\t100,\t200,\n"
                            "q4\tchr2\t+\t100\t250\t100\t100\t1\t100,\t250,\n"
                            "\n"
                            "q5\tchr3\t+\t1\t50\t1\t1\t1\t1,\t50,\n")
        whole = isoforms_parser(str(genepred))
        offsets = genepred_chromosome_offsets(str(genepred))
        assert list(offsets) == list(whole) == ["chr2", "chr1"]
        for chrom, positions in offsets.items():
            assert [r.id for r in isoforms_of_chromosome(str(genepred), positions)] == [r.id for r in whole[chrom]]


class TestReadGenome:
    """The indexed genome returns the same bases as the whole genome read with Bio.SeqIO."""

    @pytest.fixture
    def fasta_copy(self, tmp_path):
        fasta = tmp_path / "genome.fasta"
        shutil.copy(os.path.join(main_path, "test/test_data/genome/genome_test.fasta"), fasta)
        return str(fasta), str(tmp_path)

    def test_slices_match_seqio(self, fasta_copy):
        fasta, out_dir = fasta_copy
        genome = read_genome(fasta, out_dir)
        assert isinstance(genome, IndexedGenome)
        expected = {r.name: r for r in SeqIO.parse(fasta, "fasta")}
        assert list(genome) == list(expected)
        rng = random.Random(1)
        for name, record in expected.items():
            assert len(genome[name]) == len(record)
            for _ in range(500):
                start = rng.randint(-len(record) - 60, len(record) + 60)
                stop = start + rng.randint(-5, 150)
                assert str(genome[name].seq[start:stop]) == str(record.seq[start:stop])
                assert str(genome[name][start:stop].reverse_complement().seq) == \
                    str(record[start:stop].reverse_complement().seq)

    def test_falls_back_to_memory_without_samtools(self, fasta_copy, monkeypatch):
        fasta, out_dir = fasta_copy
        monkeypatch.setattr("src.commands.SAMTOOLS_PROG", "no_such_samtools_binary")
        genome = read_genome(fasta, out_dir)
        assert isinstance(genome, dict)
        assert set(genome) == {r.name for r in SeqIO.parse(fasta, "fasta")}


class TestIsoformsParser:
    @pytest.fixture
    def input_file(self):
        return os.path.join(main_path, "test/test_data/isoforms/test_isoforms.genePred")

    def count_lines(self, filename):
        with open(filename) as f:
            return sum(1 for line in f)

    def test_isoforms_parser(self, input_file):
        isoforms_by_chr = isoforms_parser(input_file)
        assert len(isoforms_by_chr.keys()) == 1
        assert len(isoforms_by_chr["chr22"]) == self.count_lines(input_file)

    def test_isoforms_parser_sorted(self, input_file):
        isoforms_by_chr = isoforms_parser(input_file)
        # Check if the isoforms are sorted by txStart
        txStarts = [isoform.txStart for isoform in isoforms_by_chr["chr22"]]
        assert txStarts == sorted(txStarts)


class TestParseCorrORF:
    @pytest.fixture
    def corrORF_file(self):
        return os.path.join(main_path, "test/test_data/orfs/corrected_ORF_test.fasta")

    def test_parse_corrORF(self, corrORF_file):
        corrORF = parse_corrORF(corrORF_file)
        assert len(corrORF) == 4
        assert corrORF["PB.96068.1"].cds_length == 336
        assert corrORF["PB.96068.1"].cds_start == 40
        assert corrORF["PB.96068.1"].cds_end == 375
        assert corrORF["PB.96068.1"].psauron_score == 0.546
        assert corrORF["PB.96068.1"].cds_type == "complete"
        assert corrORF["PB.96068.1"].protein_seq == "MSLRVGARAKRNPWASGDPGGPDQCPLVVGADAWAHCGRAGPEVQVPAVDPGGGWENRRGVPAVKRILEAQEQLCFQCPLGVSKSNKKRINLWVPQKSPIFKSSVYESTDS*"
        assert corrORF["PB.96068.1"].protein_length == 112
        assert corrORF["PB.96068.1"].proteinID == "PB.96068.1"
        assert len(corrORF["PB.124735.1"].protein_seq) == corrORF["PB.124735.1"].protein_length
        
    def test_parse_corrORF_empty_file(self):
        with patch('builtins.open', mock_open(read_data="")):
            result = parse_corrORF('dummy_file.fasta')
        
        assert len(result) == 0

    def test_parse_corrORF_invalid_format(self):
        invalid_fasta = """>Invalid_format
MDEGTYIHALNNGLFTLGAPHKEVDEGPSPPEQFTAVKLSDSRITLKSGYGKYLGINSDELVVGHSDAIGPREQWEPVFKNGKMAFSASNSRFIRCSAKSKTAGEEEMIKIRSCAERETKEKDDIPEEDKGNIKQCEI"""
        
        with patch('builtins.open', mock_open(read_data=invalid_fasta)):
            with pytest.raises(SystemExit):
                parse_corrORF('dummy_file.fasta')

    def test_parse_corrORF_missing_fields(self):
        missing_fields_fasta = """>PB.83093.1\tgene_1|GeneMark.hmm|138_aa|+|575
MDEGTYIHALNNGLFTLGAPHKEVDEGPSPPEQFTAVKLSDSRITLKSGYGKYLGINSDELVVGHSDAIGPREQWEPVFKNGKMAFSASNSRFIRCSAKSKTAGEEEMIKIRSCAERETKEKDDIPEEDKGNIKQCEI"""
        
        with patch('builtins.open', mock_open(read_data=missing_fields_fasta)):
            with pytest.raises(SystemExit):
                parse_corrORF('dummy_file.fasta')

    def test_parse_corrORF_non_integer_fields(self):
        non_integer_fasta = """>PB.83093.1\tgene_1|GeneMark.hmm|138_aa|+|575|not_an_integer
MDEGTYIHALNNGLFTLGAPHKEVDEGPSPPEQFTAVKLSDSRITLKSGYGKYLGINSDELVVGHSDAIGPREQWEPVFKNGKMAFSASNSRFIRCSAKSKTAGEEEMIKIRSCAERETKEKDDIPEEDKGNIKQCEI"""
        
        with patch('builtins.open', mock_open(read_data=non_integer_fasta)):
            with pytest.raises(SystemExit):
                parse_corrORF('dummy_file.fasta')

class TestParseTD2:
    @pytest.fixture
    def td2_file(self):
        return os.path.join(main_path, "test/test_data/orfs/TD2_test.faa")

    @pytest.fixture
    def corrORF_td2_file(self):
        return os.path.join(main_path, "test/test_data/orfs/corrORF_td2_test.fasta")

    @pytest.fixture
    def corrORF_file(self):
        return os.path.join(main_path, "test/test_data/orfs/corrected_ORF_test.fasta")

    def test_parse_TD2_goodORF(self, corrORF_td2_file, corrORF_file, td2_file):
        # Ensure the output file doesn't exist before running the function
        assert os.path.exists(corrORF_td2_file) == False, f"File {corrORF_td2_file} already exists. Abort!"
        
        orfDict = parse_TD2(corrORF_td2_file, td2_file)
        
        # Check if the correct number of ORFs were parsed
        assert len(orfDict) == 4, "Expected 4 ORFs, but got a different number"

        # Check properties of a good ORF (PB.124735.1)
        assert orfDict["PB.124735.1"].protein_length == 195, "ORF length mismatch for PB.124735.1"
        assert orfDict["PB.124735.1"].cds_start == 1312, "CDS start position mismatch for PB.124735.1"
        assert orfDict["PB.124735.1"].cds_end == 1896, "CDS end position mismatch for PB.124735.1"
        assert orfDict["PB.124735.1"].protein_seq == "MESCSVSQAGVQWHYLRSLQPAPSLFKRFSNLSLSRTWDHRCPPPCPANFLVFLVETVFLHVDQASLELVTSGDLPASASQTAGIAGMNHRTQPNVILFKNFFSFVFSFFSFLFFYFLFFLSLSFLSFFFLRRCLTLFPKLEHSGTISADCNLHLPSSSNSPASASQVAGTTGVCHYAQLIFVFLTEIEFYYLY*", "ORF sequence mismatch for PB.124735.1"
        assert orfDict["PB.124735.1"].proteinID == "PB.124735.1", "Protein ID mismatch for PB.124735.1"

        # Check properties of a fixed ORF (PB.96068.1)
        assert orfDict["PB.96068.1"].protein_length == 112, "ORF length mismatch for PB.96068.1"
        assert orfDict["PB.96068.1"].cds_start == 40, "CDS start position mismatch for PB.96068.1"
        assert orfDict["PB.96068.1"].cds_end == 375, "CDS end position mismatch for PB.96068.1"
        assert orfDict["PB.96068.1"].protein_seq == "MSLRVGARAKRNPWASGDPGGPDQCPLVVGADAWAHCGRAGPEVQVPAVDPGGGWENRRGVPAVKRILEAQEQLCFQCPLGVSKSNKKRINLWVPQKSPIFKSSVYESTDS*", "ORF sequence mismatch for PB.96068.1"
        assert orfDict["PB.96068.1"].proteinID == "PB.96068.1", "Protein ID mismatch for PB.96068.1"

        # check properties of non_PacBio
        assert orfDict["Non.standard12"].protein_length == 407, "ORF length mismatch for Non.standard12"
        assert orfDict["Non.standard12"].cds_start == 123, "CDS start position mismatch for Non.standard12"
        assert orfDict["Non.standard12"].cds_end == 1343, "CDS end position mismatch for Non.standard12"
        assert orfDict["Non.standard12"].protein_seq == "ASDFASFFADSFAADFFF*", "ORF sequence mismatch for Non.standard12"
        assert orfDict["Non.standard12"].proteinID == "Non.standard12", "Protein ID mismatch for Non.standard12"
        # Compare output file with expected file
        expected_records = list(SeqIO.parse(corrORF_file, 'fasta'))
        actual_records = list(SeqIO.parse(corrORF_td2_file, 'fasta'))
        
        # Check if the number of records in both files match
        assert len(expected_records) == len(actual_records), "Number of records in output file doesn't match expected file"
        
        # Compare each record in the output file with the expected file
        for expected, actual in zip(expected_records, actual_records):
            assert str(expected.seq) == str(actual.seq), f"Sequence mismatch for record {expected.id}"
            assert expected.id == actual.id, f"ID mismatch for record {expected.id}"
            # Eliminated because one has a tab and the other has a space
            #assert expected.description == actual.description, f"Description mismatch for record {expected.id}"

        # Clean up: remove the output file after the test
        os.remove(corrORF_td2_file)

    @pytest.mark.parametrize("transcript_id", [
        "PB.83093.1",
        "ENST00000123456.1",
        # IDs containing ':' (e.g., Isocall fusion and intergenic transcripts)
        "ENSG00000111111.1::ENSG00000222222.2|T1",
        "GENE|chr7:1234567-1240000|r|T2",
    ])
    def test_extract_variables_transcript_id(self, transcript_id):
        header = f"{transcript_id}.p1 GENE.{transcript_id}~~{transcript_id}.p1  ORF type:complete (+),psauron_score=0.998 len:138 {transcript_id}:575-988(+)"

        info = extract_variables(header)

        assert info['id_pre'] == transcript_id
        assert info['cds_start'] == 575
        assert info['cds_end'] == 988


class TestParseCounts:
    @pytest.fixture
    def fl_count_single_tsv(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_single_sample.tsv")

    @pytest.fixture
    def fl_count_single_csv(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_single_sample.csv")

    @pytest.fixture
    def fl_count_multi_tsv(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_multi_sample.tsv")

    @pytest.fixture
    def fl_count_multi_csv(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_multi_sample.csv")

    @pytest.fixture
    def fl_count_with_comments(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_with_comments.tsv")

    @pytest.fixture
    def fl_count_with_na(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_with_na.tsv")

    @pytest.fixture
    def fl_count_mixed_numeric(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_mixed_numeric.tsv")

    @pytest.fixture
    def fl_count_empty(self):
        return os.path.join(main_path, "test/test_data/abundance/fl_count_empty.tsv")

    def test_parse_counts_single_sample_tsv(self, fl_count_single_tsv):
        df = parse_counts(fl_count_single_tsv)
        
        # Single sample returns DataFrame with isoform and count_fl columns
        assert 'isoform' in df.columns
        assert 'count_fl' in df.columns
        assert len(df.columns) == 2  # isoform + 1 sample
        assert len(df) == 5
        assert df[df['isoform'] == "PB.124830.1"]['count_fl'].values[0] == 150
        assert df[df['isoform'] == "PB.103714.1"]['count_fl'].values[0] == 200
        assert df[df['isoform'] == "PB.103724.1"]['count_fl'].values[0] == 50
        assert df[df['isoform'] == "PB.103781.1"]['count_fl'].values[0] == 300
        assert df[df['isoform'] == "PB.23068.2"]['count_fl'].values[0] == 25

    def test_parse_counts_single_sample_csv(self, fl_count_single_csv):
        df = parse_counts(fl_count_single_csv)
        
        assert 'isoform' in df.columns
        assert 'count_fl' in df.columns
        assert len(df.columns) == 2
        assert len(df) == 5
        assert df[df['isoform'] == "PB.124830.1"]['count_fl'].values[0] == 150
        assert df[df['isoform'] == "PB.103714.1"]['count_fl'].values[0] == 200
        assert df[df['isoform'] == "PB.103724.1"]['count_fl'].values[0] == 50

    def test_parse_counts_multi_sample_tsv(self, fl_count_multi_tsv):
        df = parse_counts(fl_count_multi_tsv)
        
        # Multi-sample returns DataFrame with isoform and all sample columns
        assert 'isoform' in df.columns
        sample_cols = [col for col in df.columns if col != 'isoform']
        assert len(sample_cols) == 3
        assert set(sample_cols) == {"sample1", "sample2", "sample3"}
        assert len(df) == 5
        
        # Check values
        pb124830_row = df[df['isoform'] == "PB.124830.1"].iloc[0]
        assert pb124830_row["sample1"] == 150
        assert pb124830_row["sample2"] == 200
        assert pb124830_row["sample3"] == 180
        
        pb103781_row = df[df['isoform'] == "PB.103781.1"].iloc[0]
        assert pb103781_row["sample1"] == 300
        assert pb103781_row["sample2"] == 280
        assert pb103781_row["sample3"] == 310

    def test_parse_counts_multi_sample_csv(self, fl_count_multi_csv):
        df = parse_counts(fl_count_multi_csv)
        
        assert 'isoform' in df.columns
        sample_cols = [col for col in df.columns if col != 'isoform']
        assert len(sample_cols) == 3
        assert set(sample_cols) == {"sample1", "sample2", "sample3"}
        assert len(df) == 5
        
        pb103714_row = df[df['isoform'] == "PB.103714.1"].iloc[0]
        assert pb103714_row["sample1"] == 200
        assert pb103714_row["sample2"] == 220
        assert pb103714_row["sample3"] == 190

    def test_parse_counts_with_comments(self, fl_count_with_comments):
        df = parse_counts(fl_count_with_comments)
        
        # Should skip comment lines and parse correctly
        assert 'isoform' in df.columns
        assert len(df.columns) == 2  # isoform + 1 sample
        assert len(df) == 3
        assert df[df['isoform'] == "PB.124830.1"]['count_fl'].values[0] == 150
        assert df[df['isoform'] == "PB.103714.1"]['count_fl'].values[0] == 200
        assert df[df['isoform'] == "PB.103724.1"]['count_fl'].values[0] == 50

    def test_parse_counts_with_na_values(self, fl_count_with_na):
        df = parse_counts(fl_count_with_na)
        
        # NA values should be converted to 0
        assert 'isoform' in df.columns
        sample_cols = [col for col in df.columns if col != 'isoform']
        assert len(sample_cols) == 3
        
        pb124830_row = df[df['isoform'] == "PB.124830.1"].iloc[0]
        assert pb124830_row["sample1"] == 150
        assert pb124830_row["sample2"] == 0  # NA converted to 0
        assert pb124830_row["sample3"] == 180
        
        pb103724_row = df[df['isoform'] == "PB.103724.1"].iloc[0]
        assert pb103724_row["sample1"] == 0  # NA converted to 0
        assert pb103724_row["sample2"] == 60
        assert pb103724_row["sample3"] == 55

    def test_parse_counts_mixed_numeric_types(self, fl_count_mixed_numeric):
        """Fractional counts from EM-based quantifiers must be preserved."""
        df = parse_counts(fl_count_mixed_numeric)

        assert df[df['isoform'] == "PB.124830.1"]['count_fl'].values[0] == 150
        assert df[df['isoform'] == "PB.103714.1"]['count_fl'].values[0] == 200.5
        assert df[df['isoform'] == "PB.103724.1"]['count_fl'].values[0] == 50
        assert df[df['isoform'] == "PB.103781.1"]['count_fl'].values[0] == 300.75

    def test_parse_counts_subunit_fractional_not_zeroed(self, tmp_path):
        """Counts below 1 must not collapse to zero (bambu/salmon EM output)."""
        f = tmp_path / "frac.tsv"
        f.write_text("pbid\tsample1\nPB.1.1\t0.4\nPB.1.2\t0.9\nPB.1.3\t3.0\n")
        df = parse_counts(str(f))
        assert df['sample1'].tolist() == [0.4, 0.9, 3.0]

    def test_parse_counts_integer_input_stays_integer(self, fl_count_single_tsv):
        """Integer count files keep an integer dtype (PacBio FL workflows)."""
        df = parse_counts(fl_count_single_tsv)
        sample_cols = [col for col in df.columns if col != 'isoform']
        for col in sample_cols:
            assert df[col].dtype.kind in ('i', 'u')

    def test_parse_counts_empty_file(self, fl_count_empty):
        df = parse_counts(fl_count_empty)
        
        # Empty file (only header) should return DataFrame with columns but no rows
        assert 'isoform' in df.columns
        assert len(df.columns) == 2  # isoform + 1 sample column
        assert len(df) == 0
    


### read_counts_design / check_counts_design ###

from src.parsers import read_counts_design, check_counts_design, count_file_samples


def _design_file(tmp_path, content, name="design.tsv"):
    f = tmp_path / name
    f.write_text(content)
    return str(f)


class TestCountsDesign:
    def test_valid_tsv_design(self, tmp_path):
        content = "sample\tgroup\nK1\tK\nB1\tB\nK2\tK\nB2\tB\nB3\tB\n"
        assert read_counts_design(_design_file(tmp_path, content)) == \
            {"K": ["K1", "K2"], "B": ["B1", "B2", "B3"]}

    def test_valid_csv_design_with_extra_columns(self, tmp_path):
        content = "group,sample,batch\nK,K1,1\nB,B1,2\n"
        assert read_counts_design(_design_file(tmp_path, content, "design.csv")) == \
            {"K": ["K1"], "B": ["B1"]}

    @pytest.mark.parametrize("content", [
        "",                                     # empty file
        "sample\tgroup\n",                      # no rows
        "K1\tK\nB1\tB\n",                       # no header
        "sample\tcondition\nK1\tK\n",            # no group column
        "sample\tgroup\nK1\t\n",                 # empty group
        "sample\tgroup\nK1\tK\nK1\tB\n",         # sample in two groups
        "sample\tgroup\nK1\tK\nK1\tK\n",         # duplicated sample
        "sample\tgroup\nK1\tK 1\n",              # not a valid column suffix
    ])
    def test_invalid_design_exits(self, tmp_path, content):
        with pytest.raises(SystemExit):
            read_counts_design(_design_file(tmp_path, content))

    def test_check_accepts_unused_samples(self):
        design = {"K": ["K1"], "B": ["B1"]}
        assert check_counts_design(design, ["K1", "B1", "MIX"]) == design

    def test_check_missing_sample_exits(self):
        with pytest.raises(SystemExit):
            check_counts_design({"K": ["K1", "K9"]}, ["K1", "K2"])

    def test_check_single_sample_file_ignores_design(self):
        assert check_counts_design({"K": ["K1"]}, ["K1"]) == {}

    def test_check_uses_the_given_logger(self):
        """Rescue passes its own logger, and the messages name no QC-only option."""
        from unittest.mock import MagicMock
        logger = MagicMock()
        with pytest.raises(SystemExit):
            check_counts_design({"K": ["K1", "K9"]}, ["K1", "K2"], logger)
        messages = [c.args[0] for c in logger.error.call_args_list]
        assert messages[0] == "Samples in the counts design file not found in the count file: ['K9']"
        assert not any("--fl_count" in m for m in messages)


class TestCountFileSamples:
    """count_file_samples reads only the header, with the delimiter detection of parse_counts."""

    @pytest.mark.parametrize("content, name", [
        ("isoform\tS1\tS2\nPB.1.1\t1\t2\n", "counts.tsv"),
        ("isoform,S1,S2\nPB.1.1,1,2\n", "counts.csv"),
        ("# made by bambu\nisoform\tS1\tS2\nPB.1.1\t1\t2\n", "comments.tsv"),
    ])
    def test_samples(self, tmp_path, content, name):
        f = tmp_path / name
        f.write_text(content)
        assert count_file_samples(str(f)) == ["S1", "S2"]

    def test_matches_parse_counts(self):
        f = os.path.join(main_path, "test/test_data/abundance/fl_count_multi_sample.csv")
        assert count_file_samples(f) == parse_counts(f).columns[1:].tolist()
