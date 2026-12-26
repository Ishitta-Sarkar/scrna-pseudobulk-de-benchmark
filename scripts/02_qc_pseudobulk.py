#!/usr/bin/env python3
"""QC summaries and pseudobulk aggregation per donor, condition and cell type."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pseudobulk_bench.aggregate import filter_genes  # noqa: E402
from pseudobulk_bench.data import CHECKSUMS  # noqa: E402,F401
from pseudobulk_bench.pipeline import (MIN_CELLS, RESULTS, cell_count_table,  # noqa: E402
                                       eligible_cell_types, load_prepared,
                                       pseudobulk_by_donor_condition, slug, write_json)


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    counts, meta, genes, info = load_prepared()
    lib = np.asarray(counts.sum(axis=1)).ravel()
    detected = np.asarray((counts > 0).sum(axis=1)).ravel()
    meta = meta.assign(library_size=lib, genes_detected=detected)

    tab = cell_count_table(meta)
    tab.to_csv(RESULTS / "qc_cells_per_donor_condition_celltype.csv", index=False)

    counts_wide = meta.groupby(["cell_type", "donor", "condition"]).size().unstack("condition", fill_value=0)
    summary_rows = []
    eligible = eligible_cell_types(meta)
    for ct, sub in counts_wide.groupby(level=0):
        cells = meta[meta["cell_type"] == ct]
        summary_rows.append({
            "cell_type": ct,
            "n_cells_control": int(sub["control"].sum()),
            "n_cells_stimulated": int(sub["stimulated"].sum()),
            "min_cells_per_donor_control": int(sub["control"].min()),
            "min_cells_per_donor_stimulated": int(sub["stimulated"].min()),
            "median_library_size": float(cells["library_size"].median()),
            "median_genes_detected": float(cells["genes_detected"].median()),
            "eligible": ct in eligible,
        })
    summary = pd.DataFrame(summary_rows).sort_values("cell_type")
    summary.to_csv(RESULTS / "qc_celltype_summary.csv", index=False)

    lib_rows = []
    for (ct, donor, cond), sub in meta.groupby(["cell_type", "donor", "condition"]):
        lib_rows.append({
            "cell_type": ct, "donor": donor, "condition": cond, "n_cells": int(len(sub)),
            "median_library_size": float(sub["library_size"].median()),
            "median_genes_detected": float(sub["genes_detected"].median()),
        })
    pd.DataFrame(lib_rows).to_csv(RESULTS / "qc_library_sizes.csv", index=False)

    pb_rows = []
    gene_rows = []
    for ct in sorted(meta["cell_type"].unique()):
        mat, samples, sel = pseudobulk_by_donor_condition(counts, meta, ct)
        lib_pb = mat.sum(axis=1)
        for i, s in samples.iterrows():
            pb_rows.append({
                "cell_type": ct, "sample": s["sample"], "donor": s["donor"],
                "condition": s["condition"], "n_cells": int(s["n_cells"]),
                "pseudobulk_library_size": int(lib_pb[i]),
                "genes_detected_pseudobulk": int((mat[i] > 0).sum()),
            })
        if ct in eligible:
            ctrl = (samples["condition"] == "control").values
            keep_null = filter_genes(mat[ctrl])
            keep_all = filter_genes(mat)
            gene_rows.append({
                "cell_type": ct,
                "n_pseudobulk_samples_control": int(ctrl.sum()),
                "n_genes_tested_null": int(keep_null.sum()),
                "n_pseudobulk_samples_all": int(len(samples)),
                "n_genes_tested_perturbation": int(keep_all.sum()),
            })
    pd.DataFrame(pb_rows).to_csv(RESULTS / "pseudobulk_samples.csv", index=False)
    pd.DataFrame(gene_rows).to_csv(RESULTS / "genes_tested.csv", index=False)

    mult = None
    qc = {
        "dataset": "Kang et al. 2018, GEO GSE96583, batch 2 (GSM2560248 control, GSM2560249 IFN-beta stimulated)",
        **info,
        "n_donors": int(meta["donor"].nunique()),
        "donors": sorted(meta["donor"].unique()),
        "n_cells_control": int((meta["condition"] == "control").sum()),
        "n_cells_stimulated": int((meta["condition"] == "stimulated").sum()),
        "min_cells_threshold": MIN_CELLS,
        "eligible_cell_types": eligible,
        "median_library_size_singlets": float(np.median(lib)),
        "median_genes_detected_singlets": float(np.median(detected)),
    }
    write_json(qc, RESULTS / "qc_summary.json")
    print(summary.to_string(index=False))
    print("eligible:", eligible)


if __name__ == "__main__":
    main()
