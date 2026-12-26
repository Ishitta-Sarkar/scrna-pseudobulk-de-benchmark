import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pseudobulk_bench.aggregate import aggregate_pseudobulk, filter_genes  # noqa: E402
from pseudobulk_bench.de_tests import WilcoxonRankSum, bh_adjust, welch_ttest  # noqa: E402
from pseudobulk_bench.splits import balanced_splits, split_table  # noqa: E402


def test_aggregate_pseudobulk_sums_counts():
    counts = sp.csr_matrix(np.array([
        [1, 0, 2],
        [0, 3, 1],
        [4, 1, 0],
        [2, 2, 2],
    ], dtype=float))
    labels = ["d2", "d1", "d2", "d1"]
    mat, groups, n_cells = aggregate_pseudobulk(counts, labels)
    assert groups == ["d1", "d2"]
    np.testing.assert_array_equal(n_cells, [2, 2])
    np.testing.assert_array_equal(mat[0], [2, 5, 3])
    np.testing.assert_array_equal(mat[1], [5, 1, 2])
    np.testing.assert_array_equal(mat.sum(axis=0), np.asarray(counts.sum(axis=0)).ravel())


def test_filter_genes_threshold():
    pb = np.array([
        [0, 5, 10],
        [4, 5, 0],
        [5, 1, 6],
        [6, 0, 5],
    ])
    keep = filter_genes(pb, min_count=5, min_samples=2)
    assert keep.tolist() == [True, True, True]
    keep = filter_genes(pb, min_count=5, min_samples=3)
    assert keep.tolist() == [False, False, True]


def test_balanced_splits_eight_donors():
    donors = ["101", "107", "1015", "1016", "1039", "1244", "1256", "1488"]
    splits = balanced_splits(donors)
    assert len(splits) == 35
    seen = set()
    for a, b in splits:
        assert len(a) == 4 and len(b) == 4
        assert set(a).isdisjoint(b)
        assert set(a) | set(b) == set(donors)
        assert "101" in a
        key = frozenset([a, b])
        assert key not in seen
        seen.add(key)
    all_partitions = {frozenset([tuple(sorted(c)), tuple(sorted(set(donors) - set(c)))])
                      for c in combinations(donors, 4)}
    assert len(all_partitions) == 35
    assert seen == all_partitions
    table = split_table(donors)
    assert table[0]["split"] == "S01" and table[-1]["split"] == "S35"


def test_balanced_splits_requires_even_donors():
    try:
        balanced_splits(["a", "b", "c"])
    except ValueError:
        return
    raise AssertionError("expected ValueError")


def test_cell_level_tests_match_scipy():
    rng = np.random.default_rng(0)
    x = np.log1p(rng.poisson(1.5, size=(60, 50)).astype(float))
    x[:, 0] = 0.0  # constant gene
    group = np.zeros(60, dtype=bool)
    group[:25] = True
    p_w = WilcoxonRankSum(x).pvalues(group)
    ref_w = stats.mannwhitneyu(x[group], x[~group], axis=0, method="asymptotic").pvalue
    np.testing.assert_allclose(p_w[1:], ref_w[1:], rtol=1e-10, atol=1e-12)
    assert p_w[0] == 1.0
    p_t, _ = welch_ttest(x, group)
    ref_t = stats.ttest_ind(x[group], x[~group], axis=0, equal_var=False).pvalue
    np.testing.assert_allclose(p_t[1:], ref_t[1:], rtol=1e-10, atol=1e-12)


def test_bh_adjust_known_values():
    p = np.array([0.01, 0.04, 0.03, 0.005])
    q = bh_adjust(p)
    np.testing.assert_allclose(q, stats.false_discovery_control(p, method="bh"))
