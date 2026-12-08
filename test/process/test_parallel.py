import pytest
import subprocess
import os
import tempfile
import sys

from Bio import SeqIO
import pysam

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), '../..'))

class TestParallelPipeline:
    def test_parallel_run_basic(self):
        """Test the SQANTI3 pipeline using the --chunks parameter to ensure parallel processing works."""
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                "python", os.path.join(main_path, "sqanti3_qc.py"),
                "--isoforms", os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.fasta"),
                "--refGTF", os.path.join(main_path, "test", "test_data", "reference", "test_reference.gtf"),
                "--refFasta", os.path.join(main_path, "test", "test_data", "genome", "genome_test.fasta"),
                "--dir", tmpdir,
                "--output", "test_parallel",
                "--chunks", "2",
                "--report", "skip"
            ]
            
            result = subprocess.run(cmd, capture_output=True, text=True)
            
            assert result.returncode == 0, f"QC parallel run failed!\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            
            # Check for expected outputs in parallel mode
            assert os.path.exists(os.path.join(tmpdir, "test_parallel_classification.txt"))
            assert os.path.exists(os.path.join(tmpdir, "test_parallel_junctions.txt"))

            # Alignment outputs of the chunks must be combined, not lost with the split directories.
            # The alignments are kept as one sorted, indexed BAM, without the SAM
            bam = os.path.join(tmpdir, "test_parallel_corrected.bam")
            assert os.path.exists(bam) and os.path.exists(bam + ".bai")
            assert not os.path.exists(os.path.join(tmpdir, "test_parallel_corrected.sam"))
            assert os.path.exists(os.path.join(tmpdir, "test_parallel_corrected_indels.txt"))
            with pysam.AlignmentFile(bam) as h:
                header = h.header.to_dict()
                n_records = sum(1 for _ in h.fetch(until_eof=True))
            assert header["HD"]["SO"] == "coordinate"
            assert len(header["SQ"]) == 1  # one header, not one per chunk
            with open(os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.fasta")) as h:
                n_isoforms = sum(l.startswith(">") for l in h)
            assert n_records == n_isoforms


    def test_parallel_run_fastq(self):
        """FASTQ input must be split into chunks too (it used to give no chunks and crash)."""
        fastq = os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.fastq")
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                "python", os.path.join(main_path, "sqanti3_qc.py"),
                "--isoforms", fastq,
                "--refGTF", os.path.join(main_path, "test", "test_data", "reference", "test_reference.gtf"),
                "--refFasta", os.path.join(main_path, "test", "test_data", "genome", "genome_test.fasta"),
                "--dir", tmpdir,
                "--output", "test_parallel_fq",
                "--chunks", "2",
                "--report", "skip"
            ]

            result = subprocess.run(cmd, capture_output=True, text=True)

            assert result.returncode == 0, f"QC parallel FASTQ run failed!\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            with open(fastq) as h:
                n_reads = sum(1 for _ in h) // 4
            with open(os.path.join(tmpdir, "test_parallel_fq_classification.txt")) as h:
                n_rows = sum(1 for _ in h) - 1
            assert n_rows == n_reads

    def test_parallel_run_fastq_same_as_fasta(self):
        """Test that --chunks splits a FASTQ input and gives the same classification as its FASTA."""
        fasta = os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.fasta")
        with tempfile.TemporaryDirectory() as tmpdir:
            # Quality 29 is written as '>', so a FASTQ read as FASTA would give wrong records
            fastq = os.path.join(tmpdir, "test_isoforms.fastq")
            records = []
            for r in SeqIO.parse(fasta, "fasta"):
                r.letter_annotations["phred_quality"] = [29] * len(r)
                records.append(r)
            SeqIO.write(records, fastq, "fastq")

            classifications = []
            for isoforms in (fasta, fastq):
                outdir = os.path.join(tmpdir, os.path.basename(isoforms).split('.')[-1])
                cmd = [
                    "python", os.path.join(main_path, "sqanti3_qc.py"),
                    "--isoforms", isoforms,
                    "--refGTF", os.path.join(main_path, "test", "test_data", "reference", "test_reference.gtf"),
                    "--refFasta", os.path.join(main_path, "test", "test_data", "genome", "genome_test.fasta"),
                    "--dir", outdir,
                    "--output", "test_parallel",
                    "--chunks", "2",
                    "--report", "skip"
                ]

                result = subprocess.run(cmd, capture_output=True, text=True)

                assert result.returncode == 0, f"QC parallel run failed on {isoforms}!\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
                with open(os.path.join(outdir, "test_parallel_classification.txt")) as h:
                    classifications.append(h.read())

            assert classifications[0] == classifications[1]

    def test_parallel_run_aligns_once(self):
        """Test that --chunks aligns a FASTA input once instead of once per chunk."""
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                "python", os.path.join(main_path, "sqanti3_qc.py"),
                "--isoforms", os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.fasta"),
                "--refGTF", os.path.join(main_path, "test", "test_data", "reference", "test_reference.gtf"),
                "--refFasta", os.path.join(main_path, "test", "test_data", "genome", "genome_test.fasta"),
                "--dir", tmpdir,
                "--output", "test_parallel",
                "--chunks", "2",
                "--report", "skip"
            ]

            result = subprocess.run(cmd, capture_output=True, text=True)

            assert result.returncode == 0, f"QC parallel run failed!\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            with open(os.path.join(tmpdir, "logs", "sqanti3_qc.log")) as h:
                assert h.read().count("Aligning reads with Minimap2") == 1

    def test_corrected_bam_without_chunks_and_on_rerun(self):
        """Without chunks the alignments are also kept as a sorted, indexed BAM. A second run in the same
        directory reuses the corrected FASTA and takes the indels from that BAM, so its classification
        does not change."""
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                "python", os.path.join(main_path, "sqanti3_qc.py"),
                "--isoforms", os.path.join(main_path, "test", "test_data", "isoforms", "test_isoforms.fasta"),
                "--refGTF", os.path.join(main_path, "test", "test_data", "reference", "test_reference.gtf"),
                "--refFasta", os.path.join(main_path, "test", "test_data", "genome", "genome_test.fasta"),
                "--fasta",
                "--dir", tmpdir,
                "--output", "test_bam",
                "--report", "skip"
            ]
            classifications = []
            for _ in range(2):
                result = subprocess.run(cmd, capture_output=True, text=True)
                assert result.returncode == 0, f"QC run failed!\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
                with open(os.path.join(tmpdir, "test_bam_classification.txt")) as h:
                    classifications.append(h.read())
                bam = os.path.join(tmpdir, "test_bam_corrected.bam")
                assert os.path.exists(bam) and os.path.exists(bam + ".bai")
                assert not os.path.exists(os.path.join(tmpdir, "test_bam_corrected.sam"))

            assert classifications[0] == classifications[1]
            # The log is rewritten by each run: the second one did not align again
            with open(os.path.join(tmpdir, "logs", "sqanti3_qc.log")) as h:
                log = h.read()
            assert "Aligning reads with Minimap2" not in log
            assert "test_bam_corrected.fasta already exists. Using it" in log
