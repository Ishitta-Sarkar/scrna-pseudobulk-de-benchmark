"""Pseudobulk aggregation and gene filtering."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp


def aggregate_pseudobulk(counts, labels):
    """Sum raw counts over cells sharing a label.

    Parameters
    ----------
    counts : sparse matrix, cells x genes
    labels : sequence of group labels, one per cell

    Returns
    -------
    matrix : ndarray, groups x genes (float64 sums)
    groups : list of group labels in the row order of matrix
    n_cells : ndarray with the number of cells summed in each group
    """
    labels = np.asarray(labels).astype(str)
    groups = sorted(pd.unique(labels))
    codes = pd.Categorical(labels, categories=groups).codes
    indicator = sp.csr_matrix(
        (np.ones(len(codes)), (codes, np.arange(len(codes)))),
        shape=(len(groups), len(codes)),
    )
    summed = indicator @ sp.csr_matrix(counts)
    matrix = np.asarray(summed.todense(), dtype=np.float64)
    n_cells = np.bincount(codes, minlength=len(groups))
    return matrix, groups, n_cells


def filter_genes(pseudobulk, min_count=5, min_samples=None):
    """Keep genes with at least min_count counts in at least min_samples pseudobulk samples.

    The filter uses all samples of a cell type together and never uses the
    group assignment that is tested, so it cannot bias the null comparison.
    """
    pseudobulk = np.asarray(pseudobulk)
    if min_samples is None:
        min_samples = int(np.ceil(pseudobulk.shape[0] / 2))
    return (pseudobulk >= min_count).sum(axis=0) >= min_samples


def log_normalize_cells(counts, target=1e4):
    """Library-size normalise each cell to target counts and apply log1p.

    Returns a dense float64 cells-by-genes array.
    """
    counts = sp.csr_matrix(counts, dtype=np.float64)
    lib = np.asarray(counts.sum(axis=1)).ravel()
    if np.any(lib <= 0):
        raise ValueError("cells with zero library size present")
    norm = sp.diags(target / lib) @ counts
    dense = np.asarray(norm.todense(), dtype=np.float64)
    np.log1p(dense, out=dense)
    return dense
