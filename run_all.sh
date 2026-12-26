#!/usr/bin/env bash
# Reproduce every result and figure from the public GEO files.
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python3}"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg

"$PYTHON" scripts/01_download_data.py
"$PYTHON" scripts/02_qc_pseudobulk.py
"$PYTHON" scripts/03_null_calibration.py
"$PYTHON" scripts/04_perturbation_recovery.py
"$PYTHON" scripts/05_pseudoreplication_scaling.py
"$PYTHON" -m pseudobulk_bench.figures
