"""Shared steps for the benchmark scripts."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from .aggregate import aggregate_pseudobulk, filter_genes
from .data import load_kang, select_singlets

MIN_CELLS = 20
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
WORK = ROOT / "data" / "work"

ISG_PANEL = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "IFI6",
             "RSAD2", "CXCL10", "STAT1", "GBP1", "IRF7"]

METHOD_LABELS = {
    "cell_wilcoxon": "Cell-level Wilcoxon",
    "cell_welch": "Cell-level Welch t",
    "pb_edger_ql": "Pseudobulk edgeR QL",
    "pb_limma": "Pseudobulk limma moderated t",
}
METHOD_ORDER = ["cell_wilcoxon", "cell_welch", "pb_edger_ql", "pb_limma"]


def slug(cell_type: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", cell_type).strip("_")


def load_prepared():
    counts, meta, genes = load_kang(RAW)
    n_total = counts.shape[0]
    counts, meta = select_singlets(counts, meta)
    meta = meta.reset_index()
    info = {"n_cells_deposited": int(n_total), "n_cells_singlets": int(counts.shape[0]),
            "n_genes_deposited": int(counts.shape[1])}
    return counts, meta, genes, info


def cell_count_table(meta):
    tab = (meta.groupby(["cell_type", "donor", "condition"]).size()
           .unstack("condition", fill_value=0).reset_index())
    return tab


def eligible_cell_types(meta, min_cells=MIN_CELLS):
    tab = cell_count_table(meta)
    ok = []
    for ct, sub in tab.groupby("cell_type"):
        donors = meta["donor"].nunique()
        if len(sub) == donors and (sub["control"] >= min_cells).all() and (sub["stimulated"] >= min_cells).all():
            ok.append(ct)
    return sorted(ok)


def pseudobulk_by_donor_condition(counts, meta, cell_type):
    sel = (meta["cell_type"] == cell_type).values
    sub_meta = meta.loc[sel]
    labels = sub_meta["donor"].astype(str) + "|" + sub_meta["condition"].astype(str)
    mat, groups, n_cells = aggregate_pseudobulk(counts[sel], labels.values)
    samples = pd.DataFrame({
        "sample": groups,
        "donor": [g.split("|")[0] for g in groups],
        "condition": [g.split("|")[1] for g in groups],
        "n_cells": n_cells,
    })
    return mat, samples, sel


def write_json(obj, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=False)
        fh.write("\n")


def bh_by_group(df, pcol="pvalue", group_cols=("job", "method")):
    from .de_tests import bh_adjust
    out = np.empty(len(df))
    for _, idx in df.groupby(list(group_cols)).indices.items():
        out[idx] = bh_adjust(df[pcol].values[idx])
    return out
