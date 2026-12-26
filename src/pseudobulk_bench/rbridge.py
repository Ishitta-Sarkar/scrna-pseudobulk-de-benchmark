"""Exchange files with the edgeR/limma script."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R_SCRIPT = ROOT / "scripts" / "pseudobulk_de.R"


def find_rscript() -> str:
    candidates = [os.environ.get("RSCRIPT"), shutil.which("Rscript"),
                  "/workspace/mamba/envs/rjss/bin/Rscript"]
    for c in candidates:
        if c and Path(c).exists():
            return c
    raise RuntimeError("Rscript not found; install R with edgeR and limma or set RSCRIPT")


def write_counts(path: Path, matrix: np.ndarray, gene_ids, samples) -> None:
    df = pd.DataFrame(np.asarray(matrix).T, index=pd.Index(gene_ids, name="gene_id"), columns=list(samples))
    df = df.astype(np.int64)
    df.to_csv(path, sep="\t", compression="gzip")


def run_pseudobulk_de(in_dir: Path, out_dir: Path) -> str:
    out_dir.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run([find_rscript(), str(R_SCRIPT), str(in_dir), str(out_dir)],
                          check=True, capture_output=True, text=True)
    res = pd.read_csv(out_dir / "pseudobulk_de.tsv.gz", sep="\t")
    return res, proc.stdout.strip()
