#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for p in scripts/generate_Figure{01..11}.py scripts/generate_FigureS{01..12}.py scripts/generate_Supplementary_Full170.py; do
    echo "=== $p ==="
    python "$p"
done
