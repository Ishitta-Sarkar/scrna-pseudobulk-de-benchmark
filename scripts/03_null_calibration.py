#!/usr/bin/env python3
"""Null calibration: donor partitions within unstimulated (control) cells only.

Every balanced 4-vs-4 partition of the 8 donors is tested within each eligible
cell type. No biological difference between donors is expected to align with
the arbitrary group labels, so any gene called differential is a false positive
with respect to the tested contrast; the comparison of interest is how the
methods differ when cells from the same donor are treated as independent.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pseudobulk_bench.aggregate import filter_genes, log_normalize_cells  # noqa: E402
from pseudobulk_bench.de_tests import (WilcoxonRankSum, bh_adjust, summarize_pvalues,  # noqa: E402
                                       welch_ttest)
from pseudobulk_bench.pipeline import (RESULTS, WORK, eligible_cell_types, load_prepared,  # noqa: E402
                                       pseudobulk_by_donor_condition, slug, write_json)
from pseudobulk_bench.rbridge import run_pseudobulk_de, write_counts  # noqa: E402
from pseudobulk_bench.splits import split_table  # noqa: E402

QQ_POINTS = 200


def main() -> None:
    counts, meta, genes, _ = load_prepared()
    eligible = eligible_cell_types(meta)
    donors = sorted(meta["donor"].unique())
    splits = split_table(donors)
    pd.DataFrame(splits).to_csv(RESULTS / "null_splits.csv", index=False)

    in_dir = WORK / "null_in"
    out_dir = WORK / "null_out"
    in_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    rows = []
    qq_rows = []
    gene_ids = genes["gene_id"].values

    for ct in eligible:
        mat, samples, sel = pseudobulk_by_donor_condition(counts, meta, ct)
        ctrl_samples = samples["condition"].values == "control"
        pb = mat[ctrl_samples]
        pb_donors = samples.loc[ctrl_samples, "donor"].values
        keep = filter_genes(pb)
        s = slug(ct)
        write_counts(in_dir / f"{s}.counts.tsv.gz", pb[:, keep], gene_ids[keep], pb_donors)
        pd.DataFrame({"sample": pb_donors, "donor": pb_donors, "condition": "control"}).to_csv(
            in_dir / f"{s}.samples.tsv", sep="\t", index=False)

        ct_mask = sel & (meta["condition"].values == "control")
        expr = log_normalize_cells(counts[ct_mask][:, keep])
        cell_donor = meta.loc[ct_mask, "donor"].astype(str).values
        wilcox = WilcoxonRankSum(expr)

        for sp in splits:
            group_a = set(sp["group_a"].split(";"))
            in_a = np.isin(cell_donor, list(group_a))
            p_w = wilcox.pvalues(in_a)
            p_t, _ = welch_ttest(expr, in_a)
            for method, p in (("cell_wilcoxon", p_w), ("cell_welch", p_t)):
                summ = summarize_pvalues(p)
                rows.append({"cell_type": ct, "split": sp["split"], "method": method,
                             "n_cells_a": int(in_a.sum()), "n_cells_b": int((~in_a).sum()), **summ})
                qq_rows.append(qq_curve(ct, sp["split"], method, p))
            grp = ["A" if d in group_a else "B" for d in pb_donors]
            jobs.append({"job": f"{s}__{sp['split']}", "cell_type": s, "design": "group",
                         "coef": "groupA", "samples": ";".join(pb_donors),
                         "groups": ";".join(grp), "donors": ";".join(pb_donors),
                         "cell_type_label": ct, "split": sp["split"]})
        print(f"cell-level tests done: {ct}", flush=True)

    jobs_df = pd.DataFrame(jobs)
    jobs_df[["job", "cell_type", "design", "coef", "samples", "groups", "donors"]].to_csv(
        in_dir / "jobs.tsv", sep="\t", index=False)
    res, version = run_pseudobulk_de(in_dir, out_dir)
    print(version)
    lookup = jobs_df.set_index("job")
    for (job, method), sub in res.groupby(["job", "method"]):
        summ = summarize_pvalues(sub["pvalue"].values)
        ct = lookup.loc[job, "cell_type_label"]
        split = lookup.loc[job, "split"]
        rows.append({"cell_type": ct, "split": split, "method": method,
                     "n_cells_a": np.nan, "n_cells_b": np.nan, **summ})
        qq_rows.append(qq_curve(ct, split, method, sub["pvalue"].values))

    per_split = pd.DataFrame(rows).sort_values(["cell_type", "method", "split"])
    per_split.to_csv(RESULTS / "null_calibration_per_split.csv", index=False)
    qq = pd.concat(qq_rows, ignore_index=True)
    qq.to_csv(RESULTS / "null_qq_curves.csv", index=False)

    summary = (per_split.groupby(["cell_type", "method"])
               .agg(n_splits=("split", "nunique"),
                    n_genes=("n_genes", "first"),
                    median_n_fdr=("n_fdr", "median"),
                    mean_n_fdr=("n_fdr", "mean"),
                    min_n_fdr=("n_fdr", "min"),
                    max_n_fdr=("n_fdr", "max"),
                    splits_with_any_fdr=("n_fdr", lambda x: int((x > 0).sum())),
                    mean_frac_nominal=("frac_nominal", "mean"),
                    median_ks_stat=("ks_stat", "median"))
               .reset_index())
    summary.to_csv(RESULTS / "null_calibration_summary.csv", index=False)

    overall = (per_split.groupby("method")
               .agg(median_n_fdr=("n_fdr", "median"), mean_n_fdr=("n_fdr", "mean"),
                    max_n_fdr=("n_fdr", "max"),
                    fraction_splits_with_any_fdr=("n_fdr", lambda x: float((x > 0).mean())),
                    mean_frac_nominal=("frac_nominal", "mean"),
                    median_ks_stat=("ks_stat", "median"))
               .reset_index())
    write_json({
        "n_splits": len(splits),
        "cell_types": eligible,
        "donors": donors,
        "pseudobulk_software": version,
        "overall_by_method": overall.to_dict(orient="records"),
        "by_cell_type_and_method": summary.to_dict(orient="records"),
    }, RESULTS / "null_calibration.json")
    print(summary.to_string(index=False))
    print(overall.to_string(index=False))


def qq_curve(ct, split, method, p):
    p = np.sort(np.asarray(p, dtype=np.float64))
    n = p.size
    idx = np.unique(np.linspace(0, n - 1, QQ_POINTS).astype(int))
    expected = (idx + 1) / (n + 1)
    return pd.DataFrame({"cell_type": ct, "split": split, "method": method,
                         "expected_p": expected, "observed_p": p[idx]})


if __name__ == "__main__":
    main()
