"""
Process test for the minimap2 options used to map rescue candidates to rescue targets.
minimap2 reports 5 secondary alignments by default, so a candidate with more targets tied at the
best score lost some of them, and which ones depended on the content of the targets FASTA.
"""
import os
import random
import shutil
import subprocess
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, main_path)

from src.rescue_steps import MINIMAP2_RESCUE_OPTS
from src.utilities.rescue.candidate_mapping_helpers import process_sam_file

pytestmark = pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")

N_TARGETS = 12


def test_all_tied_targets_are_reported(tmp_path):
    """A candidate that matches 12 targets equally well has 12 hits with the same score."""
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(600))
    targets = [f"REF{i}" for i in range(1, N_TARGETS + 1)]
    (tmp_path / "targets.fasta").write_text("".join(f">{t}\n{seq}\n" for t in targets))
    (tmp_path / "candidates.fasta").write_text(f">PB.1.1\n{seq[50:550]}\n")

    sam_file = f"{tmp_path}/mapped.sam"
    cmd = f"minimap2 {MINIMAP2_RESCUE_OPTS} {tmp_path}/targets.fasta {tmp_path}/candidates.fasta > {sam_file}"
    subprocess.run(cmd, shell=True, check=True, stderr=subprocess.DEVNULL)
    hits = process_sam_file(sam_file)

    assert sorted(hits["mapping_hit"]) == sorted(targets)
    assert hits["alignment_score"].nunique() == 1
