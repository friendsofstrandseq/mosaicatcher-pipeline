"""Unit tests of the strandtools GC correction wrapper, on synthetic counts.

Run in the strandtools environment (workflow/envs/strandtools.yaml) with pytest:
    python -m pytest workflow/scripts/GC/test_GC_correction.py
"""

import importlib.util
import pathlib

import numpy as np
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location(
    "GC_correction", pathlib.Path(__file__).with_name("GC_correction.py")
)
gcw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gcw)

KEYS = ["chrom", "start", "cell"]


def make_counts(n_cells=6, n_bins=600, chroms=("chr1", "chr2"), seed=1):
    """Counts with a known GC bias: log mean = 0.6 x - 0.8 x^2, x = (GC - 41) / 10."""
    rng = np.random.default_rng(seed)
    per_chrom = n_bins // len(chroms)
    bins = pd.DataFrame(
        [(ch, i * 200000, (i + 1) * 200000) for ch in chroms for i in range(per_chrom)],
        columns=["chrom", "start", "end"],
    )
    bins["GC%"] = np.clip(rng.normal(41, 5, len(bins)), 28, 65)
    x = (bins["GC%"].to_numpy() - 41) / 10
    out = []
    for k in range(n_cells):
        mu = 40 * np.exp(0.6 * x - 0.8 * x**2)
        tot = rng.negative_binomial(20, 20 / (20 + mu)).astype(float)
        w = rng.binomial(tot.astype(int), 0.5).astype(float)
        df = bins[["chrom", "start", "end"]].copy()
        df["sample"] = "S"
        df["cell"] = f"S_cell{k:02d}"
        df["w"], df["c"], df["tot_count"], df["class"] = w, tot - w, tot, "WC"
        out.append(df)
    return pd.concat(out, ignore_index=True), bins


def run(counts, gc, seed=42):
    return gcw.gc_correct(counts, gc, min_count=5, n_subsample=100, seed=seed)[0]


def gc_amplitude(counts, gc):
    """log2 ratio of the highest to the lowest GC-decile median of count / cell median."""
    m = counts.merge(gc[["chrom", "start", "GC%"]], on=["chrom", "start"])
    m["r"] = m["tot_count"] / m.groupby("cell")["tot_count"].transform("median")
    med = m.groupby(pd.qcut(m["GC%"], 10, labels=False))["r"].median()
    return np.log2(med.max() / med.min())


def test_removes_gc_bias():
    counts, gc = make_counts()
    out = run(counts, gc)
    before, after = gc_amplitude(counts, gc), gc_amplitude(out, gc)
    assert before > 1.0
    assert after < before / 5


def test_output_layout():
    counts, gc = make_counts()
    out = run(counts, gc)
    assert list(out.columns) == gcw.COLUMNS
    assert (out[KEYS].to_numpy() == counts[KEYS].to_numpy()).all()
    assert not out[["w", "c", "tot_count"]].isna().any().any()
    assert np.allclose(out["w"] + out["c"], out["tot_count"])


def test_same_output_whatever_the_cell_order():
    """Regression test for the row-order dependence of DataFrame.sample (87f51d8)."""
    counts, gc = make_counts(n_cells=8)
    cells = counts["cell"].unique()[::-1]
    reordered = pd.concat(
        [counts[counts["cell"] == c] for c in cells], ignore_index=True
    )
    a = run(counts, gc)
    b = run(reordered, gc)
    assert (b[KEYS].to_numpy() == reordered[KEYS].to_numpy()).all()
    m = a.merge(b, on=KEYS, suffixes=("_a", "_b"), validate="one_to_one")
    assert np.array_equal(m["tot_count_a"], m["tot_count_b"])


def test_seed():
    counts, gc = make_counts()
    pd.testing.assert_frame_equal(run(counts, gc, seed=1), run(counts, gc, seed=1))
    assert not run(counts, gc, seed=1)["tot_count"].equals(
        run(counts, gc, seed=2)["tot_count"]
    )


def test_integer_cell_names_become_str():
    counts, gc = make_counts()
    counts["cell"] = counts["cell"].str[-2:].astype(int)
    assert run(counts, gc)["cell"].map(type).eq(str).all()


def test_bins_without_gc_are_left_uncorrected():
    counts, gc = make_counts()
    gc = gc.astype({"GC%": object})
    gc.loc[[3, 10], "GC%"] = "none"  # N-only bins
    gc = gc[gc["chrom"] != "chr2"]  # chromosome missing from the matrix
    out = run(counts, gc)
    no_gc = (counts["chrom"] == "chr2") | (
        (counts["chrom"] == "chr1") & counts["start"].isin(gc.loc[[3, 10], "start"])
    )
    for col in ["w", "c", "tot_count"]:
        assert np.array_equal(out.loc[no_gc, col], counts.loc[no_gc, col])
    assert not np.allclose(
        out.loc[~no_gc, "tot_count"], counts.loc[~no_gc, "tot_count"]
    )


def test_median_zero_fails():
    counts, gc = make_counts()
    empty = counts["cell"].isin(counts["cell"].unique()[:4])
    counts.loc[empty, ["w", "c", "tot_count"]] = 0.0
    with pytest.raises(ValueError, match="median bin count is 0"):
        run(counts, gc)


def test_chrom_names_do_not_match():
    counts, gc = make_counts()
    gc["chrom"] = gc["chrom"].str.replace("chr", "")
    gc["chrom"] = "X" + gc["chrom"]
    with pytest.raises(ValueError, match="no bin of the counts has a GC value"):
        run(counts, gc)


def test_read_gc_matrix_renames_pipeline_column(tmp_path):
    _, gc = make_counts()
    p = tmp_path / "GC_matrix.txt.gz"
    gc.rename(columns={"GC%": "%GC"}).to_csv(p, sep="\t", index=False)
    assert "GC%" in gcw.read_gc_matrix(p).columns
