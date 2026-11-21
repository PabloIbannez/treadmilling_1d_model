#!/usr/bin/env bash
# High-resolution map of the treadmilling rate over (Ua, nu_h*).
#
#   Ua     0 .. 5 in steps of 0.25                     (21 values)
#   nu_h*  0, plus 25 values log-spaced 0.01 .. 30     (26 values)
#   2 replicas x 2e8 MC steps per point  ->  1092 runs
#
# Reservoir baths, so there are no bath sizes. Ua stops at 5: beyond it the surface density
# rho_plus*e^Ua would exceed one monomer per site.
#
# Output: raw/out_grid/Ua<..>_nuh<..>_r<..>/ with the usual files, sampled every 1e4 steps (~1.3 GB in all).
# Then:   python3 analysis/reduce_grid.py   ->  data/grid.csv
#
# usage:  NPROC=<cores> ./run_grid.sh        (skips runs that already finished)
set -euo pipefail
cd "$(dirname "$0")/.."   # the repository root
RAW=raw   # where the runs go (not in git); see paths.py
make -s
UAS=$(python3 -c "print(' '.join(f'{0.25*i:g}' for i in range(21)))")
NUS="0 $(python3 -c "import numpy as np; print(' '.join(f'{v:.3g}' for v in np.geomspace(0.01, 30, 25)))")"
# Every run gets its own RNG stream (--rep), so that no two points share random numbers.
jobs=()
stream=0
for ua in $UAS; do for nu in $NUS; do for r in 0 1; do
  stream=$((stream + 1))
  d="$RAW/out_grid/Ua${ua}_nuh${nu}_r$r"
  grep -qs "finished = 1" "$d/summary.txt" && continue
  jobs+=("--Ua $ua --nuh_star $nu --rep $stream --steps 2e8 --sample 1e4 --out $d")
done; done; done
echo "${#jobs[@]} runs to do on ${NPROC:-$(nproc)} cores"
printf '%s\n' "${jobs[@]}" | xargs -P "${NPROC:-$(nproc)}" -I{} sh -c './treadmilling_1d {} > /dev/null 2>&1'
echo "all runs done"
