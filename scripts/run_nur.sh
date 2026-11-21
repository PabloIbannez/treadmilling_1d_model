#!/usr/bin/env bash
# Is the choice nu_r = 3 nu_h special? The same sweeps with nu_r/nu_h = 1, 3 and 10
# (50%, 75% and 91% GTP deep inside the filament), and 0: no nucleotide exchange inside the
# filament, as assumed by Corbin & Erickson (2020). 0 goes last so the RNG streams of the others
# do not change.
#
#   A: nu_h* = 0.68, Ua = 0 .. 5 in steps of 1, 4 replicas x 5e8 MC steps   (24 runs per ratio)
#   B: Ua = 3, nu_h* = 13 values log-spaced 0.03 .. 30, 2 replicas x 2e8    (26 runs per ratio)
#
# Output: raw/out_nur/{A,B}_.../ with the usual files.
# Then:   python3 analysis/reduce_nur.py   ->  data/nur.csv
#
# usage:  NPROC=<cores> ./run_nur.sh        (skips runs that already finished)
set -euo pipefail
cd "$(dirname "$0")/.."   # the repository root
RAW=raw   # where the runs go (not in git); see paths.py
make -s
RATIOS="1 3 10 0"
NUS=$(python3 -c "import numpy as np; print(' '.join(f'{v:.3g}' for v in np.geomspace(0.03, 30, 13)))")
jobs=()
stream=50000   # RNG streams not used by the other sweeps
for nr in $RATIOS; do
  for ua in 0 1 2 3 4 5; do for r in 0 1 2 3; do
    stream=$((stream + 1))
    d="$RAW/out_nur/A_nur${nr}_Ua${ua}_r$r"
    grep -qs "finished = 1" "$d/summary.txt" || jobs+=("--nur_ratio $nr --Ua $ua --nuh_star 0.68 --rep $stream --steps 5e8 --sample 1e4 --out $d")
  done; done
  for nu in $NUS; do for r in 0 1; do
    stream=$((stream + 1))
    d="$RAW/out_nur/B_nur${nr}_nuh${nu}_r$r"
    grep -qs "finished = 1" "$d/summary.txt" || jobs+=("--nur_ratio $nr --Ua 3 --nuh_star $nu --rep $stream --steps 2e8 --sample 1e4 --out $d")
  done; done
done
echo "${#jobs[@]} runs to do on ${NPROC:-$(nproc)} cores"
printf '%s\n' "${jobs[@]}" | xargs -P "${NPROC:-$(nproc)}" -I{} sh -c './treadmilling_1d {} > /dev/null 2>&1'
echo "all runs done"
