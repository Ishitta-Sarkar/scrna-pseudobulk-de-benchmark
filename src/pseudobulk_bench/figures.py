"""Publication figures built from the recorded result tables."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

COLORS = {
    "cell_wilcoxon": "#D55E00",
    "cell_welch": "#E69F00",
    "pb_edger_ql": "#0072B2",
    "pb_limma": "#009E73",
    "pb_edger_ql_paired": "#0072B2",
    "pb_edger_ql_unpaired": "#56B4E9",
    "pb_limma_paired": "#009E73",
    "pb_limma_unpaired": "#7FD3B6",
}
LABELS = {
    "cell_wilcoxon": "Cell Wilcoxon",
    "cell_welch": "Cell Welch t",
    "pb_edger_ql": "Pseudobulk edgeR QL",
    "pb_limma": "Pseudobulk limma",
    "pb_edger_ql_paired": "edgeR QL, paired",
    "pb_edger_ql_unpaired": "edgeR QL, unpaired",
    "pb_limma_paired": "limma, paired",
    "pb_limma_unpaired": "limma, unpaired",
}
CELL_TYPES = ["B cells", "CD14+ Monocytes", "CD4 T cells", "FCGR3A+ Monocytes"]
METHODS = ["cell_wilcoxon", "cell_welch", "pb_edger_ql", "pb_limma"]
PERT_METHODS = ["cell_wilcoxon", "cell_welch", "pb_edger_ql_unpaired", "pb_edger_ql_paired",
                "pb_limma_unpaired", "pb_limma_paired"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "legend.frameon": False,
    "svg.fonttype": "none",
})


def save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def panel_label(ax, label, x=-0.16, y=1.08):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top")


def fig1():
    per = pd.read_csv(RESULTS / "null_calibration_per_split.csv")
    qq = pd.read_csv(RESULTS / "null_qq_curves.csv")
    fig, axes = plt.subplots(2, 4, figsize=(11, 6.0), gridspec_kw={"hspace": 0.5, "wspace": 0.38})
    rng = np.random.default_rng(1)
    for j, ct in enumerate(CELL_TYPES):
        ax = axes[0, j]
        sub = per[per["cell_type"] == ct]
        data = [sub.loc[sub["method"] == m, "n_fdr"].values for m in METHODS]
        bp = ax.boxplot(data, positions=range(4), widths=0.6, patch_artist=True, showfliers=False,
                        medianprops={"color": "black", "linewidth": 1})
        for patch, m in zip(bp["boxes"], METHODS):
            patch.set_facecolor(COLORS[m])
            patch.set_alpha(0.55)
            patch.set_linewidth(0.7)
        for k, (m, vals) in enumerate(zip(METHODS, data)):
            x = k + rng.uniform(-0.18, 0.18, size=len(vals))
            ax.scatter(x, vals, s=7, color=COLORS[m], edgecolor="black", linewidth=0.25, zorder=3)
        ax.set_xticks(range(4))
        ax.set_xticklabels(["Wilcoxon", "Welch t", "edgeR QL", "limma"], fontsize=7.5,
                           rotation=35, ha="right", rotation_mode="anchor")
        ax.set_title(ct)
        if j == 0:
            ax.set_ylabel("Genes with BH FDR < 0.05\nper donor split")
            panel_label(ax, "a")

        ax = axes[1, j]
        q = qq[qq["cell_type"] == ct]
        for m in METHODS:
            qm = q[q["method"] == m]
            piv = qm.pivot_table(index="expected_p", columns="split", values="observed_p")
            x = -np.log10(piv.index.values)
            vals = np.clip(piv.values, 1e-300, 1)
            med = -np.log10(np.median(vals, axis=1))
            lo = -np.log10(np.quantile(vals, 0.75, axis=1))
            hi = -np.log10(np.quantile(vals, 0.25, axis=1))
            ax.fill_between(x, lo, hi, color=COLORS[m], alpha=0.18, linewidth=0)
            ax.plot(x, med, color=COLORS[m], linewidth=1.3, label=LABELS[m])
        lim = ax.get_xlim()[1]
        ax.plot([0, lim], [0, lim], color="black", linestyle="--", linewidth=0.7)
        ax.set_xlim(left=0)
        ax.set_xlabel("Expected -log10(p)")
        if j == 0:
            ax.set_ylabel("Observed -log10(p)\nmedian across splits")
            panel_label(ax, "b")
        ax.set_title(ct)
    handles, labels = axes[1, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Null donor partitions of unstimulated PBMCs: cell-level tests inflate false positives",
                 fontsize=11, y=1.0)
    save(fig, "fig1_null_calibration")


def fig2():
    summ = pd.read_csv(RESULTS / "perturbation_summary.csv")
    panel = pd.read_csv(RESULTS / "perturbation_isg_panel.csv")
    de = pd.read_csv(RESULTS / "perturbation_de_results.csv.gz")
    fig = plt.figure(figsize=(11.5, 8.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.15], hspace=0.42, wspace=0.45)
    x = np.arange(len(CELL_TYPES))

    ax = fig.add_subplot(gs[0, :2])
    width = 0.13
    for k, m in enumerate(PERT_METHODS):
        vals = [summ[(summ["cell_type"] == ct) & (summ["method"] == m)]["n_called_fdr05"].iloc[0]
                for ct in CELL_TYPES]
        ax.bar(x + (k - 2.5) * width, vals, width=width, color=COLORS[m], label=LABELS[m])
    ax.set_xticks(x)
    ax.set_xticklabels(CELL_TYPES)
    ax.set_ylabel("Genes with BH FDR < 0.05\n(stimulated vs control)")
    ax.set_ylim(0, 4500)
    handles_a, labels_a = ax.get_legend_handles_labels()
    ax.set_title("Differential expression calls under IFN-beta stimulation")
    panel_label(ax, "a", x=-0.08)

    ax = fig.add_subplot(gs[0, 2])
    markers = {"cell_wilcoxon": "o", "cell_welch": "o", "pb_edger_ql_unpaired": "s",
               "pb_edger_ql_paired": "s", "pb_limma_unpaired": "D", "pb_limma_paired": "D"}
    for m in PERT_METHODS:
        sub = summ[summ["method"] == m]
        ax.scatter(sub["null_mean_false_positives"] + 0.05, sub["isg_panel_called"], s=30,
                   color=COLORS[m], marker=markers[m], label=LABELS[m], edgecolor="black",
                   linewidth=0.3, alpha=0.9)
    ax.set_xscale("symlog", linthresh=0.1)
    ax.set_xlabel("Mean null false positives per split\n(control donor partitions)")
    ax.set_ylabel("ISG panel genes called\n(of 12, BH FDR < 0.05)")
    ax.set_ylim(0, 13)
    ax.set_title("ISG recovery versus null error")
    ax.text(0.5, 0.45, "All 12 panel genes were called\nby every method in every cell type",
            transform=ax.transAxes, ha="center", va="center", fontsize=7.5)
    panel_label(ax, "b")

    ax = fig.add_subplot(gs[1, 0])
    genes = ["ISG15", "IFI6", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "RSAD2", "CXCL10", "GBP1",
             "IRF7", "STAT1"]
    cols = ["cell_wilcoxon", "pb_edger_ql_paired", "pb_limma_paired"]
    p = panel[panel["cell_type"] == "CD14+ Monocytes"]
    mat = np.array([[p[(p["gene_symbol"] == g) & (p["method"] == m)]["log2fc"].iloc[0] for m in cols]
                    for g in genes])
    im = ax.imshow(mat, cmap="Reds", aspect="auto", vmin=0)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(["Cell-level\n(mean log1p)", "edgeR QL\npaired", "limma\npaired"], fontsize=7.5)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=7.5)
    for i in range(mat.shape[0]):
        for jj in range(mat.shape[1]):
            ax.text(jj, i, f"{mat[i, jj]:.1f}", ha="center", va="center", fontsize=6.5,
                    color="white" if mat[i, jj] > 0.65 * mat.max() else "black")
    ax.set_title("ISG log2 fold change, CD14+ monocytes")
    panel_label(ax, "c", x=-0.42)

    ax = fig.add_subplot(gs[1, 1])
    d = de[de["cell_type"] == "CD14+ Monocytes"]
    w = d.pivot_table(index="gene_id", columns="method", values="log2fc")
    ax.scatter(w["pb_edger_ql_paired"], w["cell_wilcoxon"], s=4, color="#555555", alpha=0.35, linewidth=0)
    pg = d[d["is_isg_panel"]].pivot_table(index="gene_symbol", columns="method", values="log2fc")
    ax.scatter(pg["pb_edger_ql_paired"], pg["cell_wilcoxon"], s=22, color="#CC79A7", edgecolor="black",
               linewidth=0.3, label="ISG panel", zorder=3)
    lims = [min(ax.get_xlim()[0], ax.get_ylim()[0]), max(ax.get_xlim()[1], ax.get_ylim()[1])]
    ax.plot(lims, lims, color="black", linestyle="--", linewidth=0.7)
    rho = spearmanr(w["pb_edger_ql_paired"], w["cell_wilcoxon"]).statistic
    ax.text(0.04, 0.95, f"Spearman rho = {rho:.2f}", transform=ax.transAxes, va="top")
    ax.set_xlabel("Pseudobulk edgeR QL log2FC (paired)")
    ax.set_ylabel("Cell-level log2FC\n(difference in mean log1p)")
    ax.set_title("Effect-size concordance, CD14+ monocytes")
    ax.legend(loc="lower right", fontsize=7.5)
    panel_label(ax, "d", x=-0.24)

    ax = fig.add_subplot(gs[1, 2])
    width = 0.36
    paired = [summ[(summ["cell_type"] == ct) & (summ["method"] == "pb_edger_ql_paired")]["n_called_fdr05"].iloc[0]
              for ct in CELL_TYPES]
    unpaired = [summ[(summ["cell_type"] == ct) & (summ["method"] == "pb_edger_ql_unpaired")]["n_called_fdr05"].iloc[0]
                for ct in CELL_TYPES]
    ax.bar(x - width / 2, unpaired, width, color=COLORS["pb_edger_ql_unpaired"], label="~ condition")
    ax.bar(x + width / 2, paired, width, color=COLORS["pb_edger_ql_paired"], label="~ donor + condition")
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace(" ", "\n", 1) for c in CELL_TYPES], fontsize=7.5)
    ax.set_ylabel("Genes with BH FDR < 0.05")
    ax.set_title("edgeR QL: unpaired vs paired design")
    ax.legend(fontsize=7.5, loc="upper right")
    panel_label(ax, "e")
    fig.suptitle("IFN-beta response: recovery of interferon-stimulated genes and effect sizes", fontsize=11)
    fig.legend(handles_a, labels_a, loc="lower center", ncol=6, fontsize=8, bbox_to_anchor=(0.5, -0.04))
    save(fig, "fig2_perturbation_recovery")


def fig3():
    per = pd.read_csv(RESULTS / "scaling_per_split.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.9), gridspec_kw={"wspace": 0.32})
    labels = ["25", "50", "100", "all"]
    xpos = np.arange(len(labels))
    per["lab"] = per["cells_per_donor_label"].astype(str)
    rng = np.random.default_rng(2)
    ax = axes[0]
    for mi, m in enumerate(METHODS):
        means = []
        for i, lab in enumerate(labels):
            vals = per[(per["method"] == m) & (per["lab"] == lab)]["n_fdr"].values
            means.append(np.mean(vals))
            offset = (mi - 1.5) * 0.12
            ax.scatter(np.full(len(vals), i + offset) + rng.uniform(-0.03, 0.03, len(vals)), vals,
                       s=5, color=COLORS[m], alpha=0.35, linewidth=0)
        ax.plot(xpos, means, marker="o", color=COLORS[m], label=LABELS[m], linewidth=1.4, markersize=4.5)
    ax.set_xticks(xpos)
    ax.set_xticklabels(["25", "50", "100", "all\n(126-779)"])
    ax.set_xlabel("Control CD14+ monocytes per donor")
    ax.set_ylabel("Genes with BH FDR < 0.05\nper null donor split")
    ax.set_title("False positives versus cells per donor")
    ax.legend(fontsize=7.5, loc="center left", bbox_to_anchor=(0.0, 0.62))
    panel_label(ax, "a")

    ax = axes[1]
    for m in METHODS:
        vals = [per[(per["method"] == m) & (per["lab"] == lab)]["frac_nominal"].mean() for lab in labels]
        ax.plot(xpos, vals, marker="o", color=COLORS[m], label=LABELS[m], linewidth=1.4, markersize=4.5)
    ax.axhline(0.05, color="black", linestyle="--", linewidth=0.7)
    ax.text(1.5, 0.0385, "uniform expectation (0.05)", fontsize=7, va="top", ha="center")
    ax.set_xticks(xpos)
    ax.set_xticklabels(["25", "50", "100", "all\n(126-779)"])
    ax.set_xlabel("Control CD14+ monocytes per donor")
    ax.set_ylabel("Fraction of genes with nominal p < 0.05")
    ax.set_title("Nominal p-value rejection rate")
    panel_label(ax, "b")
    fig.suptitle("Pseudoreplication grows with the number of cells per donor", fontsize=11)
    save(fig, "fig3_pseudoreplication_scaling")


def main():
    fig1()
    fig2()
    fig3()
    print("figures written to", FIGURES)


if __name__ == "__main__":
    main()
