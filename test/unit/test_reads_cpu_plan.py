"""
test_reads_cpu_plan.py

Unit tests for the way SQANTI-reads shares its CPUs among the samples
(sample_cpu_plan, thread_jobs, the -j/-n parser), for run_workers,
which runs the samples and the chunks in their own processes, and for the
memory estimates of the samples.

Version: 1.2
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-12-09
"""
import argparse
import logging
import os
import signal
import sys
from types import SimpleNamespace

import pysam
import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

import sqanti3_reads
from sqanti3_reads import sample_cpu_plan, thread_jobs
from src.commands import KILLED_EXIT_CODE, run_command
from src.parallel import WorkerKilledError, run_workers
from src.reads_argparse import auto_or_positive_int


class TestSampleCpuPlan:
    """The samples at once times their CPUs never pass the budget."""

    @pytest.mark.parametrize("cpus, n_samples, jobs, chunks, available, expected", [
        (32, 3, 'auto', 'auto', 64, (3, 10, 10)),  # fewer samples than CPUs: chunks use them
        (8, 20, 'auto', 'auto', 64, (8, 1, 1)),    # more samples than CPUs: the rest wait
        (16, 4, 2, 'auto', 64, (2, 8, 8)),         # -j caps the samples at once
        (16, 4, 'auto', 1, 64, (4, 4, 1)),         # an explicit -n is kept
        (64, 4, 'auto', 'auto', 8, (4, 2, 2)),     # -t above the CPUs the job may use
        (1, 5, 'auto', 'auto', 8, (1, 1, 1)),
        (8, 1, 'auto', 3, 8, (1, 8, 3)),
    ])
    def test_plan(self, cpus, n_samples, jobs, chunks, available, expected):
        assert sample_cpu_plan(cpus, n_samples, jobs, chunks, available) == expected

    @pytest.mark.parametrize("cpus", [1, 3, 8, 32])
    @pytest.mark.parametrize("n_samples", [1, 2, 6, 40])
    @pytest.mark.parametrize("jobs", ['auto', 1, 4])
    @pytest.mark.parametrize("available", [1, 4, 48])
    def test_budget(self, cpus, n_samples, jobs, available):
        workers, sample_cpus, sample_chunks = sample_cpu_plan(
            cpus, n_samples, jobs, 'auto', available)
        assert workers >= 1 and sample_cpus >= 1
        assert workers <= n_samples
        assert workers * sample_cpus <= min(cpus, available)
        assert sample_chunks == sample_cpus


class TestJobsOption:
    """-j and -n take 'auto' or a positive integer."""

    @pytest.mark.parametrize("value, expected", [("auto", "auto"), ("1", 1), ("12", 12)])
    def test_valid(self, value, expected):
        assert auto_or_positive_int(value) == expected

    @pytest.mark.parametrize("value", ["0", "-2", "two", "1.5", ""])
    def test_invalid(self, value):
        with pytest.raises(argparse.ArgumentTypeError):
            auto_or_positive_int(value)

    def test_defaults_are_auto(self):
        args = sqanti3_reads.reads_argparser().parse_args(
            ["--refGTF", "ref.gtf", "-de", "design.csv"])
        assert args.jobs == 'auto' and args.chunks == 'auto'

    def test_thread_jobs(self, monkeypatch):
        monkeypatch.setattr(sqanti3_reads, "available_cpu_count", lambda: 6)
        assert thread_jobs(SimpleNamespace(jobs='auto', cpus=10)) == 6
        assert thread_jobs(SimpleNamespace(jobs='auto', cpus=4)) == 4
        assert thread_jobs(SimpleNamespace(jobs=2, cpus=10)) == 2


def _write(path, text):
    """Worker that writes a file, to check that it ran."""
    with open(path, "w") as handle:
        handle.write(text)


def _fail():
    """Worker that stops with an error, as a failed SQANTI3-QC run does."""
    sys.exit(1)


def _kill_self():
    """Worker killed by SIGKILL, as the kernel kills one out of memory."""
    os.kill(os.getpid(), signal.SIGKILL)


class TestRunWorkers:
    """Every worker runs, and a failed one stops the run."""

    def test_all_run(self, tmp_path):
        workers = [(f"w{i}", _write, (str(tmp_path / f"{i}.txt"), str(i)))
                   for i in range(5)]
        run_workers(workers, 2, shared_inputs=True)
        assert sorted(os.listdir(tmp_path)) == [f"{i}.txt" for i in range(5)]

    def test_failure_is_reported(self, tmp_path):
        workers = [("ok", _write, (str(tmp_path / "ok.txt"), "x")),
                   ("bad", _fail, ())]
        with pytest.raises(RuntimeError, match=r"bad \(exit code 1\)"):
            run_workers(workers, 2, shared_inputs=True)
        assert (tmp_path / "ok.txt").exists()

    def test_killed_worker_exit_code(self):
        # A worker killed by the kernel for lack of memory ends with -9
        workers = [("oom", _kill_self, ())]
        with pytest.raises(RuntimeError, match=r"oom \(exit code -9\)"):
            run_workers(workers, 1, shared_inputs=True)

    def test_killed_worker_is_told_apart(self):
        # Killed by SIGKILL (-9), or passing on 137 from its own killed worker
        for target in (_kill_self, _exit_killed):
            with pytest.raises(WorkerKilledError):
                run_workers([("oom", target, ())], 1, shared_inputs=True)

    def test_other_failure_is_not_a_kill(self):
        with pytest.raises(RuntimeError) as error:
            run_workers([("bad", _fail, ())], 1, shared_inputs=True)
        assert not isinstance(error.value, WorkerKilledError)


def _exit_killed():
    """Worker that ends with the exit code of a killed process (137)."""
    sys.exit(KILLED_EXIT_CODE)


def test_killed_command_exits_137(tmp_path):
    """A command killed by SIGKILL (as the kernel does out of memory) ends the run with 137."""
    with pytest.raises(SystemExit) as error:
        run_command("kill -9 $$", logging.getLogger("test"), str(tmp_path / "logs" / "kill.log"))
    assert error.value.code == KILLED_EXIT_CODE


class TestMemoryEstimates:
    """Reads of an input file and samples at once by memory."""

    def test_reads_of_an_indexed_bam(self, tmp_path):
        sam = tmp_path / "s.sam"
        sam.write_text("@SQ\tSN:chr1\tLN:1000\n"
                       + "".join(f"r{i}\t0\tchr1\t{i + 1}\t60\t10M\t*\t0\t0\t*\t*\n"
                                 for i in range(7)))
        bam = str(tmp_path / "s.bam")
        pysam.sort("-o", bam, str(sam))
        pysam.index(bam)
        assert sqanti3_reads.estimate_reads(bam) == 7

    def test_reads_from_the_size_of_the_file(self, tmp_path):
        fastq = tmp_path / "s.fastq"
        fastq.write_bytes(b"x" * 10_000)
        assert sqanti3_reads.estimate_reads(str(fastq)) == 10_000 // sqanti3_reads.INPUT_BYTES_PER_READ_DEFAULT

    @pytest.mark.parametrize("budget, sizes, jobs, expected", [
        (100, [30, 10], 8, 3),   # three of the largest sample fit
        (100, [300], 8, 1),      # one sample never waits for memory
        (100, [10], 4, 4),       # the CPUs are the limit
        (100, [0, 0], 4, 4),     # no estimate
    ])
    def test_memory_capped_jobs(self, monkeypatch, budget, sizes, jobs, expected):
        monkeypatch.setattr(sqanti3_reads, "memory_budget", lambda: budget)
        assert sqanti3_reads.memory_capped_jobs(jobs, sizes) == expected
