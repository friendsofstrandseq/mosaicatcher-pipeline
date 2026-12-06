"""GC bias correction with strandtools (replaces GC_correction.R).

LOWESS fit of log(count / median) against bin GC content on a GC-stratified
subsample, then division of each bin by the fitted trend
(strandtools.normalization.gc_correction).

The core is gc_correct(), importable without Snakemake (see
test_GC_correction.py).
"""

import sys
import types

from tqdm import std as tqdm_std

# strandtools imports tqdm.notebook, which needs ipywidgets: use the console bar.
sys.modules["tqdm.notebook"] = types.SimpleNamespace(tqdm=tqdm_std.tqdm)

import matplotlib

matplotlib.use("Agg")

import inspect
import os
import tempfile

import numpy as np
import pandas as pd
from strandtools.normalization import gc_correction

KEYS = ["chrom", "start", "cell"]
COLUMNS = ["chrom", "start", "end", "sample", "cell", "w", "c", "tot_count", "class"]


def read_gc_matrix(path):
    """GC matrix with its GC column renamed to "GC%", the name strandtools expects
    (the pipeline matrices name it "%GC")."""
    gc = pd.read_csv(path, sep="\t")
    gc_cols = [c for c in gc.columns if "GC" in c]
    if not gc_cols:
        raise ValueError(f"no GC column in {path}")
    return gc.rename(columns={gc_cols[0]: "GC%"})


def gc_correct(counts, gc, min_count, n_subsample, seed, plot=False):
    """Reproducible call of strandtools gc_correction.

    counts: library-size-normalised counts (COLUMNS). gc: GC matrix with a "GC%"
    column. Returns the corrected counts, same rows in the same order as `counts`.
    """
    counts = counts.copy()
    counts["cell"] = counts["cell"].astype(str)
    if counts.duplicated(KEYS).any():
        raise ValueError("duplicated (chrom, start, cell) rows in the counts")

    # With a pooled median of 0, strandtools computes exp(log(x / 0)) * 0 = NaN for
    # every bin and returns only zeros: fail instead.
    if not counts["tot_count"].median() > 0:
        raise ValueError(
            "median bin count is 0: too few reads for the GC correction "
            "(cells below multistep_normalisation_options.min_reads_cell?)"
        )

    gc_values = gc[["chrom", "start"]].assign(
        GC=pd.to_numeric(gc["GC%"].where(gc["GC%"] != "none"))
    )
    has_gc = (
        counts[["chrom", "start"]]
        .merge(gc_values, on=["chrom", "start"], how="left", validate="many_to_one")[
            "GC"
        ]
        .notna()
        .to_numpy()
    )
    if not has_gc.any():
        raise ValueError(
            "no bin of the counts has a GC value: chromosome names or bin size "
            "differ between the counts and the GC matrix"
        )

    # The per-GC-decile subsample is random: seed it so reruns give the same output.
    # The seed alone is not enough: DataFrame.sample() draws rows by position, and the
    # row order of the input depends on the order in which cells were listed upstream
    # (it differs between runs). Draw from a fully ordered table, then give the rows
    # back in input order so the output layout does not change.
    input_rows = counts.copy()
    counts = counts.sort_values(KEYS, kind="mergesort").reset_index(drop=True)
    np.random.seed(seed)
    kwargs = {}
    if "random_state" in inspect.signature(gc_correction).parameters:
        kwargs["random_state"] = seed  # strandtools versions that take the seed

    with tempfile.TemporaryDirectory() as tmp:
        gc_path = os.path.join(tmp, "GC_matrix.tsv")
        gc.to_csv(gc_path, sep="\t", index=False)
        norm = gc_correction(
            counts,
            min_count=min_count,
            n_subsample=n_subsample,
            plot=plot,
            GC_path=gc_path,
            **kwargs,
        )

    norm["cell"] = norm["cell"].astype(str)
    norm = input_rows[KEYS].merge(norm, on=KEYS, how="left", validate="one_to_one")
    norm = norm[COLUMNS]

    # Bins without GC value (N-only bins, contigs missing from the matrix): strandtools
    # 73b38f3 gives them the correction of the lowest GC value (np.argmin over NaN
    # distances returns 0). Leave them uncorrected instead.
    for col in ["w", "c", "tot_count"]:
        norm.loc[~has_gc, col] = input_rows.loc[~has_gc, col].to_numpy()

    if len(norm) != len(input_rows) or norm[["w", "c", "tot_count"]].isna().any().any():
        raise ValueError("GC correction returned missing or NaN values")
    return norm, int((~has_gc).sum())


if "snakemake" in globals():
    import matplotlib.pyplot as plt

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")

    counts = pd.read_csv(snakemake.input.counts_scaled)
    gc = read_gc_matrix(snakemake.params.gc_matrix)
    norm, n_no_gc = gc_correct(
        counts,
        gc,
        min_count=snakemake.params.gc_min_reads,
        n_subsample=snakemake.params.gc_n_subsample,
        seed=snakemake.params.seed,
        plot=True,
    )

    plt.gcf().savefig(snakemake.output.plot, dpi=150, bbox_inches="tight")
    plt.close("all")

    norm.to_csv(snakemake.output.counts_scaled_gc, index=False)
    print(
        f"GC correction done: {len(norm)} bins, {norm['cell'].nunique()} cells, "
        f"{n_no_gc} bins without GC value left uncorrected"
    )
