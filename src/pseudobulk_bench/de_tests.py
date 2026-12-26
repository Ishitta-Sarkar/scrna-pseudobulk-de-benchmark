"""Cell-level differential expression tests and multiple-testing summaries."""
from __future__ import annotations

import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests


class WilcoxonRankSum:
    """Two-sided Wilcoxon rank-sum (Mann-Whitney) test for every gene.

    Ranks and tie corrections depend only on the set of cells, not on the
    group labels, so they are computed once and reused for every donor split.
    The normal approximation with tie correction and continuity correction is
    used, matching scipy.stats.mannwhitneyu(method="asymptotic").
    """

    def __init__(self, expr):
        expr = np.asarray(expr, dtype=np.float64)
        self.n = expr.shape[0]
        self.ranks = stats.rankdata(expr, axis=0)
        tie = np.zeros(expr.shape[1])
        for j in range(expr.shape[1]):
            _, c = np.unique(expr[:, j], return_counts=True)
            tie[j] = np.sum(c.astype(np.float64) ** 3 - c)
        self.tie = tie

    def pvalues(self, in_group_a):
        in_group_a = np.asarray(in_group_a, dtype=bool)
        n1 = int(in_group_a.sum())
        n2 = self.n - n1
        n = self.n
        rank_sum = self.ranks[in_group_a].sum(axis=0)
        u = rank_sum - n1 * (n1 + 1) / 2.0
        mu = n1 * n2 / 2.0
        var = n1 * n2 / 12.0 * ((n + 1) - self.tie / (n * (n - 1)))
        with np.errstate(divide="ignore", invalid="ignore"):
            sigma = np.sqrt(var)
            diff = u - mu
            z = (diff - 0.5 * np.sign(diff)) / sigma
            p = 2.0 * stats.norm.sf(np.abs(z))
        p[~np.isfinite(p)] = 1.0
        return np.clip(p, 0.0, 1.0)

    def log2fc(self, expr, in_group_a):
        """Difference in mean log1p-normalised expression, rescaled to log2."""
        return log2fc_from_log1p(expr, in_group_a)


def log2fc_from_log1p(expr, in_group_a):
    in_group_a = np.asarray(in_group_a, dtype=bool)
    diff = expr[in_group_a].mean(axis=0) - expr[~in_group_a].mean(axis=0)
    return diff / np.log(2.0)


def welch_ttest(expr, in_group_a):
    """Two-sided Welch t-test per gene (columns). Returns (p, log2fc)."""
    expr = np.asarray(expr, dtype=np.float64)
    in_group_a = np.asarray(in_group_a, dtype=bool)
    a = expr[in_group_a]
    b = expr[~in_group_a]
    na, nb = a.shape[0], b.shape[0]
    ma, mb = a.mean(axis=0), b.mean(axis=0)
    va, vb = a.var(axis=0, ddof=1), b.var(axis=0, ddof=1)
    se2 = va / na + vb / nb
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (ma - mb) / np.sqrt(se2)
        df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
        p = 2.0 * stats.t.sf(np.abs(t), df)
    p[~np.isfinite(p)] = 1.0
    return np.clip(p, 0.0, 1.0), (ma - mb) / np.log(2.0)


def bh_adjust(p):
    p = np.asarray(p, dtype=np.float64)
    if p.size == 0:
        return p
    return multipletests(p, method="fdr_bh")[1]


def summarize_pvalues(p, fdr_threshold=0.05, nominal=0.05):
    """Count discoveries and test nominal p-values for uniformity."""
    p = np.asarray(p, dtype=np.float64)
    q = bh_adjust(p)
    ks = stats.kstest(p, "uniform")
    return {
        "n_genes": int(p.size),
        "n_fdr": int(np.sum(q < fdr_threshold)),
        "n_nominal": int(np.sum(p < nominal)),
        "frac_nominal": float(np.mean(p < nominal)),
        "ks_stat": float(ks.statistic),
        "ks_pvalue": float(ks.pvalue),
        "median_p": float(np.median(p)),
    }
