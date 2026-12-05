"""Tests of the majority vote in SV call merging: ties must be deterministic and
must not favour any SV type or haplotype.

Run with:  pytest workflow/scripts/postprocessing/group_nearby_calls_test.py
"""

import collections
import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent / (
    "group_nearby_calls_of_same_AF_and_generate_output_table.pl"
)
PERL = shutil.which("perl")
pytestmark = pytest.mark.skipif(PERL is None, reason="perl is not installed")

HEADER = (
    "chrom start end sample cell strand_state_class scalar num_bins sv_call_name "
    "sv_call_haplotype sv_call_name_2nd sv_call_haplotype_2nd llr_to_ref "
    "llr_to_2nd af pass/fail"
).split()

# (sv_call_name, sv_call_haplotype, llr_to_ref). The llr values differ on purpose:
# they are not comparable between SV types and must not decide a tie.
DEL = ("del_h1", "0010", 18.7)
DEL_H2 = ("del_h2", "1000", 4.8)
DUP = ("dup_h1", "2010", 4.8)
INV = ("inv_h1", "0111", 9.0)
IDUP = ("idup_h1", "1110", 7.0)
COMPLEX = ("complex", "2200", 2.0)

N_SEGMENTS = 2000


def segment(index, calls, sample="S", gap=1000000):
    """Rows of one segment, one cell per call."""
    start = index * (1000000 + gap)
    return [
        ["chr1", start, start + 1000000, sample, f"cell{k}", "WC", 1, 5]
        + [name, hap, "complex", "2200", llr, 1.0, 0.3, "PASS"]
        for k, (name, hap, llr) in enumerate(calls)
    ]


def merge(tmp_path, segments, hash_seed=0):
    table = tmp_path / "calls.tsv"
    rows = [HEADER] + [row for rows in segments for row in rows]
    table.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return subprocess.run(
        [PERL, "-w", str(SCRIPT), str(table)],
        env=dict(os.environ, PERL_HASH_SEED=str(hash_seed)),
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def consensus(output, column):
    index = {"type": 4, "haplotype": 5}[column]
    return [line.split(", ")[index] for line in output.splitlines()[1:]]


def mixed_segments():
    """Adjacent segments (so that grouping happens) with and without ties."""
    rng = random.Random(1)
    calls = [DEL, DEL_H2, DUP, INV, IDUP, COMPLEX]
    return [
        segment(i, rng.choices(calls, k=rng.randint(1, 6)), gap=0) for i in range(60)
    ]


def assert_even(winners, labels):
    counts = collections.Counter(winners)
    assert sum(counts.values()) == N_SEGMENTS
    assert set(counts) == set(labels)
    expected = 1 / len(labels)
    for label in labels:
        assert abs(counts[label] / N_SEGMENTS - expected) < 0.04, counts


def test_clear_majority_wins_whatever_the_llr(tmp_path):
    out = merge(tmp_path, [segment(0, [DEL, DUP, DUP])])
    assert consensus(out, "type") == ["dup"]
    assert consensus(out, "haplotype") == ["2010"]


def test_output_is_identical_for_any_hash_seed(tmp_path):
    segments = mixed_segments()
    assert len({merge(tmp_path, segments, seed) for seed in range(20)}) == 1


def test_output_does_not_depend_on_cell_order(tmp_path):
    segments = mixed_segments()
    reference = merge(tmp_path, segments)
    rng = random.Random(2)
    for _ in range(10):
        shuffled = [rng.sample(rows, len(rows)) for rows in segments]
        assert merge(tmp_path, shuffled) == reference


@pytest.mark.parametrize(
    "calls",
    [[DEL, DUP], [DEL, COMPLEX], [DUP, INV], [DEL, DUP, INV, IDUP, COMPLEX]],
    ids=["del-dup", "del-complex", "dup-inv", "five-way"],
)
def test_sv_type_ties_favour_no_type(tmp_path, calls):
    out = merge(tmp_path, [segment(i, calls) for i in range(N_SEGMENTS)])
    assert_even(consensus(out, "type"), [name.split("_")[0] for name, _, _ in calls])


@pytest.mark.parametrize(
    "calls",
    [[DEL, DEL_H2], [DEL, DUP, COMPLEX]],
    ids=["h1-h2", "three-way"],
)
def test_haplotype_ties_favour_no_haplotype(tmp_path, calls):
    out = merge(tmp_path, [segment(i, calls) for i in range(N_SEGMENTS)])
    assert_even(consensus(out, "haplotype"), [hap for _, hap, _ in calls])


def test_same_segment_is_not_decided_alike_in_every_sample(tmp_path):
    winners = collections.Counter(
        consensus(merge(tmp_path, [segment(0, [DEL, DUP], sample=f"S{i}")]), "type")[0]
        for i in range(200)
    )
    assert 70 < winners["del"] < 130, winners
