#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1-}" in quick|full) ;; *) echo "usage: ./verify.sh quick|full" >&2; exit 2 ;; esac
[ "$#" = 1 ] || exit 2
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 BLIS_NUM_THREADS=1
python="${PYTHON:-python3}"
"$python" -B -O startup.py
"$python" -B -O verify.py
"$python" -I -B -O obstruction.py
if [ "$1" = full ]; then
    "$python" -B -O regions.py --controls
    "$python" -B -O controls.py
    "$python" -I -B -O obstruction_controls.py
else
    "$python" -B -O regions.py
fi
"$python" -B -O data.py
echo "PASS $1"
