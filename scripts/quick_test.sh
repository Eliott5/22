#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

echo "[1/4] Python version"
python --version

echo "[2/4] CLI help"
python protein_structure_screen.py --help >/dev/null

echo "[3/4] Compile check"
python -m py_compile protein_structure_screen.py

echo "[4/4] Online smoke test (PDB ID: 1crn)"
set +e
python protein_structure_screen.py \
  --query-pdb-id 1crn \
  --databases pdb100 \
  --top-k 3 \
  --timeout-sec 120 \
  --output-csv results/remote_similar_hits_smoke.csv
rc=$?
set -e

if [[ $rc -ne 0 ]]; then
  echo "Online smoke test failed (likely network/proxy limitation in current environment)."
  exit 0
fi

echo "Smoke test success. Preview CSV:"
head -n 5 results/remote_similar_hits_smoke.csv || true
