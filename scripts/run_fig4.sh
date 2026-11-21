#!/usr/bin/env bash
# Runs behind Figure 4 of the paper: the (Ua, nu_h*) grid of the figure.
#   raw/out_fig4/sweep/Ua<..>_nuh<..>_r<..>   6 replicas x 5e8 steps per point
#   raw/out_fig4/kino/Ua<..>_nuh<..>          5e5 steps, finely sampled, for the kinograms
set -euo pipefail
cd "$(dirname "$0")/.."   # the repository root
RAW=raw   # where the runs go (not in git); see paths.py
make -s
# Every run gets its own RNG stream (--rep), so that no two points share random numbers.
jobs=()
stream=0
for ua in 0 1 2 3 4 5; do for nu in 0 0.34 0.68; do
  for r in 0 1 2 3 4 5; do
    stream=$((stream + 1))
    jobs+=("--Ua $ua --nuh_star $nu --rep $stream --steps 5e8 --sample 1e4 --out $RAW/out_fig4/sweep/Ua${ua}_nuh${nu}_r$r")
  done
done; done
for ua in 0 1 3; do for nu in 0 0.34 0.68; do
  stream=$((stream + 1))
  jobs+=("--Ua $ua --nuh_star $nu --rep $stream --steps 5e5 --sample 500 --equil 0 --out $RAW/out_fig4/kino/Ua${ua}_nuh${nu}")
done; done
printf '%s\n' "${jobs[@]}" | xargs -P "${NPROC:-15}" -I{} sh -c './treadmilling_1d {} > /dev/null 2>&1'
echo "all runs done"
