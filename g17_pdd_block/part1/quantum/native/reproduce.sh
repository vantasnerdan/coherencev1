#!/usr/bin/env bash
# Reproduce a NEW native trajectory only when independently authorized.
set -euo pipefail
NATIVE=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
OUT=${1:?Usage: reproduce.sh FRESH_OUTPUT_DIRECTORY [LAMMPS_EXECUTABLE]}
LMP=${2:-lmp}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 "$NATIVE/quantum.py" --data "$NATIVE/inputs/thermal.data" \
  --out "$OUT" --beads 8 --steps 20000 --dt-fs .5 --periodic \
  --force-law ace-d3 --coordinate-stride 500 --gpu \
  --lmp "$LMP" --wall-seconds 28800
