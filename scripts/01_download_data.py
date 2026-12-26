#!/usr/bin/env python3
"""Download the Kang et al. 2018 PBMC data (GEO accession GSE96583, batch 2).

Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583
Files are written to data/raw/ and checked against recorded SHA-256 checksums.
Existing files with matching checksums are not downloaded again.
"""
from __future__ import annotations

import shutil
import sys
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pseudobulk_bench.data import GEO_BASE, sha256  # noqa: E402

RAW = ROOT / "data" / "raw"

CHECKSUMS = {
    "GSE96583_RAW.tar": "e5d41a3248a813f99d68fd5c9eb9773de7f46a83680a67f4a02d683b8955fe80",
    "GSE96583_batch2.genes.tsv.gz": "93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca",
    "GSE96583_batch2.total.tsne.df.tsv.gz": "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09",
    "GSM2560248_2.1.mtx.gz": "32add28a0b3397d9ef3f220b7a6a55e98e60fe7b66fe48d0986d634df8ca0013",
    "GSM2560248_barcodes.tsv.gz": "d58d8d55cbe4a12757207784b3bc9227bf200c9100ca15131176e9f8159c955e",
    "GSM2560249_2.2.mtx.gz": "8aecc98a7ac4957bbc2570f87ebe8ce97332a5bcdbf557d40bd5aabfd287bdc5",
    "GSM2560249_barcodes.tsv.gz": "9bb38e080dfae81036fbcd9902c6c6254a4466aa85f70705479be3b2d6679d55",
}
FROM_TAR = [
    "GSM2560248_2.1.mtx.gz",
    "GSM2560248_barcodes.tsv.gz",
    "GSM2560249_2.2.mtx.gz",
    "GSM2560249_barcodes.tsv.gz",
]
DIRECT = ["GSE96583_batch2.genes.tsv.gz", "GSE96583_batch2.total.tsne.df.tsv.gz"]


def fetch(name: str) -> None:
    dest = RAW / name
    if dest.exists() and sha256(dest) == CHECKSUMS[name]:
        print(f"present  {name}")
        return
    url = f"{GEO_BASE}/{name}"
    print(f"download {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url, timeout=600) as resp, open(tmp, "wb") as fh:
        shutil.copyfileobj(resp, fh)
    tmp.replace(dest)


def check(name: str) -> None:
    got = sha256(RAW / name)
    if got != CHECKSUMS[name]:
        raise SystemExit(f"checksum mismatch for {name}: {got}")


def main() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    for name in DIRECT:
        fetch(name)
        check(name)
    missing = [n for n in FROM_TAR if not ((RAW / n).exists() and sha256(RAW / n) == CHECKSUMS[n])]
    if missing:
        fetch("GSE96583_RAW.tar")
        check("GSE96583_RAW.tar")
        with tarfile.open(RAW / "GSE96583_RAW.tar") as tar:
            for n in FROM_TAR:
                member = tar.getmember(n)
                member.name = Path(member.name).name
                tar.extract(member, RAW)
    for n in FROM_TAR:
        check(n)
        print(f"verified {n}")
    print("All input files are present and match their recorded checksums.")


if __name__ == "__main__":
    main()
