#!/usr/bin/env python3
"""Real perturbation: IFN-beta stimulated versus control within each cell type.

Pseudobulk models are fitted with an unpaired design (~ condition) and with the
paired donor design (~ donor + condition). Cell-level tests pool cells across
donors. Recovery is scored on a panel of canonical interferon-stimulated genes.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pseudobulk_bench.aggregate import filter_genes, log_normalize_cells  # noqa: E402
from pseudobulk_bench.de_tests import WilcoxonRankSum, bh_adjust, welch_ttest  # noqa: E402
from pseudobulk_bench.pipeline import (ISG_PANEL, RESULTS, WORK, eligible_cell_types,  # noqa: E402
                                       load_prepared, pseudobulk_by_donor_condition, slug,
                                       write_json)
from pseudobulk_bench.rbridge import run_pseudobulk_de, write_counts  # noqa: E402

FDR = 0.05


def main() -> None:
    counts, meta, genes, _ = load_prepared()
    eligible = eligible_cell_types(meta)
    gene_ids = genes["gene_id"].values
    symbols = genes["gene_symbol"].values

    in_dir = WORK / "pert_in"
    out_dir = WORK / "pert_out"
    in_dir.mkdir(parents=True, exist_ok=True)
    jobs = []
    cell_rows = []

    for ct in eligible:
        mat, samples, sel = pseudobulk_by_donor_condition(counts, meta, ct)
        keep = filter_genes(mat)
        s = slug(ct)
        write_counts(in_dir / f"{s}.counts.tsv.gz", mat[:, keep], gene_ids[keep], samples["sample"])
        samples[["sample", "donor", "condition"]].to_csv(in_dir / f"{s}.samples.tsv", sep="\t", index=False)
        for design, coef, tag in (("condition", "conditionstimulated", "unpaired"),
                                  ("donor + condition", "conditionstimulated", "paired")):
            jobs.append({"job": f"{s}__{tag}", "cell_type": s, "design": design, "coef": coef,
                         "samples": ";".join(samples["sample"]),
                         "groups": ";".join(["A"] * len(samples)),
                         "donors": ";".join(samples["donor"].astype(str)),
                         "cell_type_label": ct, "design_label": tag})

        expr = log_normalize_cells(counts[sel][:, keep])
        stim = meta.loc[sel, "condition"].values == "stimulated"
        wilcox = WilcoxonRankSum(expr)
        p_w = wilcox.pvalues(stim)
        lfc_w = wilcox.log2fc(expr, stim)
        p_t, lfc_t = welch_ttest(expr, stim)
        for method, p, lfc in (("cell_wilcoxon", p_w, lfc_w), ("cell_welch", p_t, lfc_t)):
            cell_rows.append(pd.DataFrame({
                "cell_type": ct, "method": method, "design": "cells pooled across donors",
                "gene_id": gene_ids[keep], "gene_symbol": symbols[keep],
                "log2fc": lfc, "pvalue": p}))
        print(f"cell-level tests done: {ct}", flush=True)

    jobs_df = pd.DataFrame(jobs)
    jobs_df[["job", "cell_type", "design", "coef", "samples", "groups", "donors"]].to_csv(
        in_dir / "jobs.tsv", sep="\t", index=False)
    res, version = run_pseudobulk_de(in_dir, out_dir)
    lookup = jobs_df.set_index("job")
    sym_map = dict(zip(gene_ids, symbols))
    pb_rows = []
    for (job, method), sub in res.groupby(["job", "method"]):
        tag = lookup.loc[job, "design_label"]
        pb_rows.append(pd.DataFrame({
            "cell_type": lookup.loc[job, "cell_type_label"],
            "method": method + ("_paired" if tag == "paired" else "_unpaired"),
            "design": "~ donor + condition" if tag == "paired" else "~ condition",
            "gene_id": sub["gene_id"].values,
            "gene_symbol": [sym_map[g] for g in sub["gene_id"].values],
            "log2fc": sub["log2fc"].values,
            "pvalue": sub["pvalue"].values,
        }))
    allres = pd.concat(cell_rows + pb_rows, ignore_index=True)
    allres["fdr"] = np.nan
    for _, idx in allres.groupby(["cell_type", "method"]).indices.items():
        allres.loc[allres.index[idx], "fdr"] = bh_adjust(allres.loc[allres.index[idx], "pvalue"].values)
    allres["is_isg_panel"] = allres["gene_symbol"].isin(ISG_PANEL)
    allres = allres.sort_values(["cell_type", "method", "gene_id"])
    allres.to_csv(RESULTS / "perturbation_de_results.csv.gz", index=False, float_format="%.6g")

    null = pd.read_csv(RESULTS / "null_calibration_summary.csv")
    null_map = {(r.cell_type, r.method): r for r in null.itertuples()}

    rows = []
    for (ct, method), sub in allres.groupby(["cell_type", "method"]):
        called = sub["fdr"] < FDR
        panel = sub[sub["is_isg_panel"]]
        panel_called = panel["fdr"] < FDR
        base = method.replace("_paired", "").replace("_unpaired", "")
        null_mean = float(null_map[(ct, base)].mean_n_fdr)
        null_median = float(null_map[(ct, base)].median_n_fdr)
        n_called = int(called.sum())
        rows.append({
            "cell_type": ct, "method": method, "design": sub["design"].iloc[0],
            "n_genes": int(len(sub)),
            "n_called_fdr05": n_called,
            "n_called_up": int((called & (sub["log2fc"] > 0)).sum()),
            "n_called_down": int((called & (sub["log2fc"] < 0)).sum()),
            "isg_panel_tested": int(len(panel)),
            "isg_panel_called": int(panel_called.sum()),
            "isg_panel_called_up": int((panel_called & (panel["log2fc"] > 0)).sum()),
            "isg_recall": float(panel_called.sum() / len(panel)) if len(panel) else np.nan,
            "null_mean_false_positives": null_mean,
            "null_median_false_positives": null_median,
            "null_fraction_of_calls": float(null_mean / n_called) if n_called else np.nan,
        })
    summary = pd.DataFrame(rows).sort_values(["cell_type", "method"])
    summary.to_csv(RESULTS / "perturbation_summary.csv", index=False)

    panel = allres[allres["is_isg_panel"]].copy()
    panel.to_csv(RESULTS / "perturbation_isg_panel.csv", index=False, float_format="%.6g")

    conc = []
    methods = sorted(allres["method"].unique())
    for ct in eligible:
        sub = allres[allres["cell_type"] == ct]
        wide = sub.pivot_table(index="gene_id", columns="method", values="log2fc")
        for i, m1 in enumerate(methods):
            for m2 in methods[i + 1:]:
                ok = wide[[m1, m2]].dropna()
                rho = stats.spearmanr(ok[m1], ok[m2]).statistic
                pear = stats.pearsonr(ok[m1], ok[m2]).statistic
                conc.append({"cell_type": ct, "method_1": m1, "method_2": m2,
                             "n_genes": int(len(ok)), "spearman_rho": float(rho),
                             "pearson_r": float(pear)})
    conc = pd.DataFrame(conc)
    conc.to_csv(RESULTS / "perturbation_log2fc_concordance.csv", index=False)

    write_json({
        "contrast": "IFN-beta stimulated vs control",
        "fdr_threshold": FDR,
        "isg_panel": ISG_PANEL,
        "isg_panel_source": "Canonical type I interferon-stimulated genes (Schneider et al. 2014, Annu Rev Immunol; Schoggins & Rice 2011, Curr Opin Virol), as induced in Kang et al. 2018",
        "pseudobulk_software": version,
        "summary": summary.to_dict(orient="records"),
    }, RESULTS / "perturbation_recovery.json")
    pd.set_option("display.width", 250)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
