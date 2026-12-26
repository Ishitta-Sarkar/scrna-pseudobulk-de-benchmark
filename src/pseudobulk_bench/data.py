"""Loading and preparing the Kang et al. 2018 PBMC data (GEO GSE96583, batch 2)."""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl"

# SHA-256 checksums of the GEO files used (recorded at download).
CHECKSUMS = {
    "GSE96583_batch2.genes.tsv.gz": "93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca",
    "GSE96583_batch2.total.tsne.df.tsv.gz": "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09",
    "GSM2560248_2.1.mtx.gz": "32add28a0b3397d9ef3f220b7a6a55e98e60fe7b66fe48d0986d634df8ca0013",
    "GSM2560249_2.2.mtx.gz": "8aecc98a7ac4957bbc2570f87ebe8ce97332a5bcdbf557d40bd5aabfd287bdc5",
    "GSM2560248_barcodes.tsv.gz": "d58d8d55cbe4a12757207784b3bc9227bf200c9100ca15131176e9f8159c955e",
}

CTRL_MATRIX = "GSM2560248_2.1.mtx.gz"
STIM_MATRIX = "GSM2560249_2.2.mtx.gz"


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_kang(raw_dir: str | Path):
    """Return cells-by-genes raw counts (CSR), cell metadata and gene table.

    The control (GSM2560248) and IFN-beta stimulated (GSM2560249) matrices are
    stacked in that order. The cell metadata table on GEO is stored in the same
    order (all control cells followed by all stimulated cells). Some barcodes
    occur in both libraries; the deposit distinguishes the stimulated copies
    with a "-11" suffix, so cells are matched by position and the match is
    checked against the barcodes and the condition labels.
    """
    raw_dir = Path(raw_dir)
    genes = pd.read_csv(raw_dir / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None,
                        names=["gene_id", "gene_symbol"])
    meta = pd.read_csv(raw_dir / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t", index_col=0)
    bc_ctrl = pd.read_csv(raw_dir / "GSM2560248_barcodes.tsv.gz", header=None)[0].astype(str).values
    bc_stim = pd.read_csv(raw_dir / "GSM2560249_barcodes.tsv.gz", header=None)[0].astype(str).values

    n_ctrl, n_stim = len(bc_ctrl), len(bc_stim)
    if len(meta) != n_ctrl + n_stim:
        raise ValueError("metadata row count does not match the two barcode lists")
    cond = meta["stim"].astype(str).values
    if not (np.all(cond[:n_ctrl] == "ctrl") and np.all(cond[n_ctrl:] == "stim")):
        raise ValueError("metadata is not ordered as control block followed by stimulated block")
    idx = meta.index.astype(str).values
    if not np.array_equal(idx[:n_ctrl], bc_ctrl):
        raise ValueError("control barcodes do not match metadata order")
    stim_idx = idx[n_ctrl:]
    same = stim_idx == bc_stim
    renamed = np.array([s.endswith("-11") and s[:-3] == b[:-2] for s, b in zip(stim_idx, bc_stim)])
    if not np.all(same | renamed):
        raise ValueError("stimulated barcodes do not match metadata order")

    x_ctrl = scipy.io.mmread(raw_dir / CTRL_MATRIX).T.tocsr()
    x_stim = scipy.io.mmread(raw_dir / STIM_MATRIX).T.tocsr()
    if x_ctrl.shape[0] != n_ctrl or x_stim.shape[0] != n_stim:
        raise ValueError("matrix dimensions do not match barcode lists")
    counts = sp.vstack([x_ctrl, x_stim]).tocsr()
    if counts.shape[1] != len(genes):
        raise ValueError("gene table length does not match matrix columns")
    if not np.all(counts.data == np.round(counts.data)):
        raise ValueError("count matrix is not integer-valued")
    counts.data = counts.data.astype(np.float64)

    meta = meta.copy()
    meta.index.name = "barcode"
    meta["condition"] = np.where(meta["stim"].astype(str) == "ctrl", "control", "stimulated")
    meta["donor"] = meta["ind"].astype(str)
    meta["cell_type"] = meta["cell"].astype(str).replace({"nan": np.nan})
    meta["library"] = ["GSM2560248"] * n_ctrl + ["GSM2560249"] * n_stim
    return counts, meta, genes


def select_singlets(counts, meta):
    """Keep cells labelled as singlets in the deposit and carrying a cell-type label."""
    keep = (meta["multiplets"].astype(str) == "singlet").values & meta["cell_type"].notna().values
    return counts[keep].tocsr(), meta.loc[keep].copy()
