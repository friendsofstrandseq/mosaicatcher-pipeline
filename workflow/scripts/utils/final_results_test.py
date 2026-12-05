"""Tests of the inputs of the per-sample final_results rule.

Run with:  pytest workflow/scripts/utils/final_results_test.py
(needs pytest, pandas and snakemake; no workflow is run)

get_all_plots lives in a rule file that cannot be imported, so its source is
taken from workflow/rules/common.smk and executed with stand-in globals.
"""

import logging
import re
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
from snakemake.io import expand

COMMON = Path(__file__).resolve().parents[2] / "rules" / "common.smk"
RUN = "/data/run"
PLATES = ["plateA", "plateB", "plateC"]


def _function_source(name):
    lines = COMMON.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(f"def {name}("))
    body = [lines[start]]
    for line in lines[start + 1 :]:
        if line and not line.startswith((" ", "#")):
            break
        body.append(line)
    return "\n".join(body)


def _inputs_of(plate, tmp_path, **overrides):
    info = tmp_path / f"{plate}.info"
    rows = "".join(f"{plate}\tcell{i}\n" for i in range(8))
    info.write_text("# header\n" * 13 + "sample\tcell\n" + rows)

    config = {
        "data_location": RUN,
        "arbigent": False,
        "ploidy": True,
        "scTRIP_multiplot": True,
        "genome_browsing_files_generation": True,
        "breakpointR": True,
        "chromosomes": ["chr17"],
        "methods": {"stringent": {"filter": "TRUE"}},
    }
    config.update(overrides)
    checkpoint = SimpleNamespace(
        get=lambda **kwargs: SimpleNamespace(output=SimpleNamespace(info=str(info)))
    )
    namespace = {
        "pd": pd,
        "expand": expand,
        "config": config,
        "logger": logging.getLogger("test"),
        "checkpoints": SimpleNamespace(filter_bad_cells_from_mosaic_count=checkpoint),
        "cell_per_sample": {name: ["cell"] * 8 for name in PLATES},
        "plottype_counts": ["raw", "normalised"],
    }
    exec(_function_source("get_all_plots"), namespace)
    return namespace["get_all_plots"](SimpleNamespace(sample=plate))


@pytest.mark.parametrize("arbigent", [False, True])
def test_final_results_of_a_plate_depends_on_that_plate_only(tmp_path, arbigent):
    inputs = _inputs_of("plateB", tmp_path, arbigent=arbigent)

    foreign = [p for p in inputs if not p.startswith(f"{RUN}/plateB/")]
    assert foreign == []


def test_count_plots_of_the_plate_are_still_requested(tmp_path):
    inputs = _inputs_of("plateB", tmp_path)

    assert f"{RUN}/plateB/plots/counts/CountComplete.raw.pdf" in inputs
    assert f"{RUN}/plateB/plots/counts/CountComplete.normalised.pdf" in inputs


def test_arbigent_plot_of_the_plate_is_still_requested(tmp_path):
    inputs = _inputs_of("plateB", tmp_path, arbigent=True)

    assert (
        f"{RUN}/plateB/arbigent/regenotyper_allsamples_bulk/qc/lineplot_gts.pdf"
        in inputs
    )
