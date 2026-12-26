"""Check that every number reported in README.md matches the recorded results."""
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
README = (ROOT / "README.md").read_text()

METHOD_FROM_LABEL = {
    "Cell Wilcoxon": "cell_wilcoxon",
    "Cell Welch t": "cell_welch",
    "Pseudobulk edgeR QL": "pb_edger_ql",
    "Pseudobulk limma": "pb_limma",
    "edgeR QL unpaired": "pb_edger_ql_unpaired",
    "edgeR QL paired": "pb_edger_ql_paired",
    "limma unpaired": "pb_limma_unpaired",
    "limma paired": "pb_limma_paired",
}


def tables():
    """Return all markdown tables in the README as lists of rows (lists of cells)."""
    out, current = [], []
    for line in README.splitlines():
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if all(re.fullmatch(r":?-+:?", c) for c in cells):
                continue
            current.append(cells)
        elif current:
            out.append(current)
            current = []
    if current:
        out.append(current)
    return out


def find_table(header_start):
    for t in tables():
        if t[0][:len(header_start)] == header_start:
            return t
    raise AssertionError(f"table not found: {header_start}")


def num(text):
    return float(text.replace(",", ""))


def close(a, b, tol=0.006):
    return abs(float(a) - float(b)) <= tol


def test_dataset_table():
    t = find_table(["Item", "Value"])
    rows = {r[0]: r[1] for r in t[1:]}
    qc = json.loads((RESULTS / "qc_summary.json").read_text())
    assert "GSE96583" in rows["Accession"]
    m = re.search(r"([\d,]+) deposited cells; ([\d,]+) singlets", rows["Cells"])
    assert int(m.group(1).replace(",", "")) == qc["n_cells_deposited"]
    assert int(m.group(2).replace(",", "")) == qc["n_cells_singlets"]
    assert int(rows["Genes"].replace(",", "")) == qc["n_genes_deposited"]
    assert rows["Donors"].startswith(str(qc["n_donors"]))


def test_qc_table():
    t = find_table(["Cell type", "Control cells"])
    qc = pd.read_csv(RESULTS / "qc_celltype_summary.csv").set_index("cell_type")
    genes = pd.read_csv(RESULTS / "genes_tested.csv").set_index("cell_type")
    assert len(t) - 1 == len(qc)
    for row in t[1:]:
        ct = row[0]
        assert int(row[1]) == qc.loc[ct, "n_cells_control"]
        assert int(row[2]) == qc.loc[ct, "n_cells_stimulated"]
        assert int(row[3]) == qc.loc[ct, "min_cells_per_donor_control"]
        assert int(row[4]) == qc.loc[ct, "min_cells_per_donor_stimulated"]
        if bool(qc.loc[ct, "eligible"]):
            assert row[7] == "yes"
            assert int(row[5]) == genes.loc[ct, "n_genes_tested_null"]
            assert int(row[6]) == genes.loc[ct, "n_genes_tested_perturbation"]
        else:
            assert row[7] == "no"


def test_null_table():
    t = find_table(["Cell type", "Method", "Median genes FDR < 0.05"])
    s = pd.read_csv(RESULTS / "null_calibration_summary.csv").set_index(["cell_type", "method"])
    assert len(t) - 1 == len(s)
    for row in t[1:]:
        r = s.loc[(row[0], METHOD_FROM_LABEL[row[1]])]
        assert close(num(row[2]), r["median_n_fdr"])
        assert close(num(row[3]), r["mean_n_fdr"])
        assert int(row[4]) == r["max_n_fdr"]
        assert int(row[5]) == r["splits_with_any_fdr"]
        assert close(num(row[6]), r["mean_frac_nominal"], 0.0006)
        assert close(num(row[7]), r["median_ks_stat"], 0.0006)


def test_null_text_statements():
    per = pd.read_csv(RESULTS / "null_calibration_per_split.csv")
    n_comb = per.groupby(["cell_type", "split"]).ngroups
    cell = per[per["method"].isin(["cell_wilcoxon", "cell_welch"])]
    assert (cell["n_fdr"] > 0).all()
    m = re.search(r"every one of the (\d+) cell type and split combinations", README)
    assert int(m.group(1)) == n_comb
    m = re.search(r"median of ([\d.]+) genes for the Wilcoxon test and ([\d.]+) for the Welch t-test", README)
    assert close(float(m.group(1)), per.loc[per["method"] == "cell_wilcoxon", "n_fdr"].median(), 0.01)
    assert close(float(m.group(2)), per.loc[per["method"] == "cell_welch", "n_fdr"].median(), 0.01)
    m = re.search(r"edgeR QL called at least one gene in (\d+) of (\d+) combinations and limma in (\d+) of", README)
    assert int(m.group(1)) == int((per.loc[per["method"] == "pb_edger_ql", "n_fdr"] > 0).sum())
    assert int(m.group(3)) == int((per.loc[per["method"] == "pb_limma", "n_fdr"] > 0).sum())
    assert int(m.group(2)) == n_comb
    for meth in ["pb_edger_ql", "pb_limma"]:
        assert per.loc[per["method"] == meth, "n_fdr"].median() == 0
    m = re.search(r"maximum (\d+) genes, CD4 T cells", README)
    assert int(m.group(1)) == per.loc[(per["method"] == "pb_edger_ql") & (per["cell_type"] == "CD4 T cells"), "n_fdr"].max()
    splits = pd.read_csv(RESULTS / "null_splits.csv")
    assert len(splits) == 35


def test_perturbation_table():
    t = find_table(["Cell type", "Method", "Design"])
    s = pd.read_csv(RESULTS / "perturbation_summary.csv").set_index(["cell_type", "method"])
    assert len(t) - 1 == len(s)
    for row in t[1:]:
        r = s.loc[(row[0], METHOD_FROM_LABEL[row[1]])]
        assert int(row[3]) == r["n_genes"]
        assert int(row[4]) == r["n_called_fdr05"]
        assert int(row[5]) == r["n_called_up"]
        assert int(row[6]) == r["n_called_down"]
        called, tested = row[7].split("/")
        assert int(called) == r["isg_panel_called"] and int(tested) == r["isg_panel_tested"]
        assert close(num(row[8]), r["null_mean_false_positives"])


def test_perturbation_text_statements():
    s = pd.read_csv(RESULTS / "perturbation_summary.csv")
    assert (s["isg_panel_called_up"] == 12).all()
    cd4 = s[s["cell_type"] == "CD4 T cells"].set_index("method")["n_called_fdr05"]
    m = re.search(r"edgeR QL: (\d+) versus (\d+); limma: (\d+) versus (\d+)", README)
    assert [int(v) for v in m.groups()] == [cd4["pb_edger_ql_paired"], cd4["pb_edger_ql_unpaired"],
                                            cd4["pb_limma_paired"], cd4["pb_limma_unpaired"]]
    for ct, sub in s.groupby("cell_type"):
        v = sub.set_index("method")["n_called_fdr05"]
        assert v["pb_edger_ql_paired"] > v["pb_edger_ql_unpaired"]
        assert v["pb_limma_paired"] > v["pb_limma_unpaired"]
    conc = pd.read_csv(RESULTS / "perturbation_log2fc_concordance.csv")
    m = re.search(r"was ([\d.]+) \(B cells\), ([\d.]+) \(CD14\+ monocytes\), ([\d.]+) \(CD4 T cells\) and ([\d.]+) \(FCGR3A\+ monocytes\)", README)
    assert m, "concordance sentence not found"
    for ct, val in zip(["B cells", "CD14+ Monocytes", "CD4 T cells", "FCGR3A+ Monocytes"], m.groups()):
        r = conc[(conc["cell_type"] == ct) &
                 (((conc["method_1"] == "cell_wilcoxon") & (conc["method_2"] == "pb_edger_ql_paired")) |
                  ((conc["method_2"] == "cell_wilcoxon") & (conc["method_1"] == "pb_edger_ql_paired")))]
        assert close(float(val), r["spearman_rho"].iloc[0], 0.0006)


def test_scaling_table():
    t = find_table(["Cells per donor", "Method"])
    s = pd.read_csv(RESULTS / "scaling_summary.csv")
    s["cells_per_donor_label"] = s["cells_per_donor_label"].astype(str)
    s = s.set_index(["cells_per_donor_label", "method"])
    assert len(t) - 1 == len(s)
    for row in t[1:]:
        r = s.loc[(row[0], METHOD_FROM_LABEL[row[1]])]
        assert int(row[2]) == r["n_tests"]
        assert close(num(row[3]), r["median_n_fdr"])
        assert close(num(row[4]), r["mean_n_fdr"])
        assert close(num(row[5]), r["mean_frac_nominal"], 0.0006)


def test_scaling_text_statements():
    s = pd.read_csv(RESULTS / "scaling_summary.csv")
    s["cells_per_donor_label"] = s["cells_per_donor_label"].astype(str)
    s = s.set_index(["cells_per_donor_label", "method"])
    m = re.search(r"from a median of (\d+) gene at 25 cells to (\d+) \(Wilcoxon\) and (\d+) \(Welch\)", README)
    assert int(m.group(1)) == s.loc[("25", "cell_wilcoxon"), "median_n_fdr"]
    assert int(m.group(2)) == s.loc[("all", "cell_wilcoxon"), "median_n_fdr"]
    assert int(m.group(3)) == s.loc[("all", "cell_welch"), "median_n_fdr"]
    m = re.search(r"edgeR QL had a higher median \((\d+)\) than the cell-level tests \((\d+)\)", README)
    assert int(m.group(1)) == s.loc[("25", "pb_edger_ql"), "median_n_fdr"]
    assert int(m.group(2)) == s.loc[("25", "cell_wilcoxon"), "median_n_fdr"]
    info = json.loads((RESULTS / "scaling.json").read_text())
    m = re.search(r"one donor has (\d+) control CD14\+ monocytes", README)
    assert int(m.group(1)) == info["min_control_cells_per_donor"]


def test_figures_exist():
    for name in ["fig1_null_calibration", "fig2_perturbation_recovery", "fig3_pseudoreplication_scaling"]:
        assert (ROOT / "figures" / f"{name}.png").stat().st_size > 10000
        assert (ROOT / "figures" / f"{name}.svg").stat().st_size > 10000
        assert f"figures/{name}.png" in README
