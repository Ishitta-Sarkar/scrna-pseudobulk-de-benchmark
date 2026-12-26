#!/usr/bin/env python3
"""Pseudoreplication scaling: null false positives versus cells per donor.

Control CD14+ monocytes are subsampled to a fixed number of cells per donor
(25, 50, 100), with three independent draws, and the full set of control cells
is included as the largest point. The same 35 balanced donor partitions and the
same gene set (filtered on the full control pseudobulk) are used at every size.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pseudobulk_bench.aggregate import filter_genes, log_normalize_cells  # noqa: E402
from pseudobulk_bench.de_tests import WilcoxonRankSum, summarize_pvalues, welch_ttest  # noqa: E402
from pseudobulk_bench.pipeline import RESULTS, WORK, load_prepared, slug, write_json  # noqa: E402
from pseudobulk_bench.rbridge import run_pseudobulk_de, write_counts  # noqa: E402
from pseudobulk_bench.splits import split_table  # noqa: E402

CELL_TYPE = "CD14+ Monocytes"
SIZES = [25, 50, 100]
N_DRAWS = 3
SEED = 2018


def main() -> None:
    counts, meta, genes, _ = load_prepared()
    gene_ids = genes["gene_id"].values
    donors = sorted(meta["donor"].unique())
    splits = split_table(donors)
    mask = ((meta["cell_type"] == CELL_TYPE) & (meta["condition"] == "control")).values
    sub_counts = counts[mask]
    sub_donor = meta.loc[mask, "donor"].astype(str).values
    min_per_donor = int(pd.Series(sub_donor).value_counts().min())

    # Fixed gene set from the full control pseudobulk of this cell type.
    full_pb = np.vstack([np.asarray(sub_counts[sub_donor == d].sum(axis=0)).ravel() for d in donors])
    keep = filter_genes(full_pb)
    lib_all = np.asarray(sub_counts.sum(axis=1)).ravel()

    rng = np.random.default_rng(SEED)
    settings = []
    for size in SIZES:
        if size > min_per_donor:
            continue
        for draw in range(1, N_DRAWS + 1):
            idx = []
            for d in donors:
                pool = np.flatnonzero(sub_donor == d)
                idx.extend(rng.choice(pool, size=size, replace=False).tolist())
            settings.append((f"n{size}_d{draw}", size, draw, np.sort(np.array(idx))))
    settings.append(("all", None, 1, np.arange(sub_counts.shape[0])))

    in_dir = WORK / "scale_in"
    out_dir = WORK / "scale_out"
    in_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    rows = []
    s = slug(CELL_TYPE)
    for name, size, draw, idx in settings:
        cs = sub_counts[idx]
        ds = sub_donor[idx]
        pb = np.vstack([np.asarray(cs[ds == d].sum(axis=0)).ravel() for d in donors])
        write_counts(in_dir / f"{name}.counts.tsv.gz", pb[:, keep], gene_ids[keep], donors)
        pd.DataFrame({"sample": donors, "donor": donors, "condition": "control"}).to_csv(
            in_dir / f"{name}.samples.tsv", sep="\t", index=False)
        lib = lib_all[idx]
        norm = sp.diags(1e4 / lib) @ cs[:, keep].tocsr()
        expr = np.asarray(norm.todense(), dtype=np.float64)
        np.log1p(expr, out=expr)
        wilcox = WilcoxonRankSum(expr)
        n_per_donor = size if size is not None else None
        for spl in splits:
            group_a = set(spl["group_a"].split(";"))
            in_a = np.isin(ds, list(group_a))
            for method, p in (("cell_wilcoxon", wilcox.pvalues(in_a)), ("cell_welch", welch_ttest(expr, in_a)[0])):
                rows.append({"setting": name, "cells_per_donor": n_per_donor, "draw": draw,
                             "split": spl["split"], "method": method,
                             "n_cells_total": int(len(idx)), **summarize_pvalues(p)})
            grp = ["A" if d in group_a else "B" for d in donors]
            jobs.append({"job": f"{name}__{spl['split']}", "cell_type": name, "design": "group",
                         "coef": "groupA", "samples": ";".join(donors), "groups": ";".join(grp),
                         "donors": ";".join(donors)})
        print(f"cell-level tests done: {name}", flush=True)

    jobs_df = pd.DataFrame(jobs)
    jobs_df.to_csv(in_dir / "jobs.tsv", sep="\t", index=False)
    res, version = run_pseudobulk_de(in_dir, out_dir)
    for (job, method), sub in res.groupby(["job", "method"]):
        name, split = job.split("__")
        size = None if name == "all" else int(name.split("_")[0][1:])
        draw = 1 if name == "all" else int(name.split("_d")[1])
        n_total = int(sub_counts.shape[0]) if size is None else size * len(donors)
        rows.append({"setting": name, "cells_per_donor": size, "draw": draw, "split": split,
                     "method": method, "n_cells_total": n_total,
                     **summarize_pvalues(sub["pvalue"].values)})

    per_split = pd.DataFrame(rows)
    per_split["cells_per_donor_label"] = per_split["cells_per_donor"].apply(
        lambda v: "all" if pd.isna(v) else str(int(v)))
    per_split = per_split.sort_values(["setting", "method", "split"])
    per_split.to_csv(RESULTS / "scaling_per_split.csv", index=False)

    summ = (per_split.groupby(["cells_per_donor_label", "method"])
            .agg(n_tests=("split", "size"),
                 median_n_fdr=("n_fdr", "median"),
                 mean_n_fdr=("n_fdr", "mean"),
                 min_n_fdr=("n_fdr", "min"),
                 max_n_fdr=("n_fdr", "max"),
                 mean_frac_nominal=("frac_nominal", "mean"))
            .reset_index())
    order = {str(x): i for i, x in enumerate(SIZES)}
    order["all"] = len(SIZES)
    summ["_o"] = summ["cells_per_donor_label"].map(order)
    summ = summ.sort_values(["_o", "method"]).drop(columns="_o")
    summ.to_csv(RESULTS / "scaling_summary.csv", index=False)

    write_json({
        "cell_type": CELL_TYPE,
        "condition": "control",
        "sizes": SIZES,
        "draws_per_size": N_DRAWS,
        "seed": SEED,
        "min_control_cells_per_donor": min_per_donor,
        "full_control_cells": int(sub_counts.shape[0]),
        "full_control_cells_per_donor": {d: int((sub_donor == d).sum()) for d in donors},
        "n_genes_tested": int(keep.sum()),
        "n_splits": len(splits),
        "size_note": "200 cells per donor was not possible: one donor has fewer than 200 control CD14+ monocytes.",
        "pseudobulk_software": version,
        "summary": summ.to_dict(orient="records"),
    }, RESULTS / "scaling.json")
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
