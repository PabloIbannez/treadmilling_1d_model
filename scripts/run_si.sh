#!/usr/bin/env bash
# Runs behind Figures S3 and S4 of the paper, laid out as analysis/reduce.py expects (sweep/ and kino/ per bundle):
#   out_si/S4S5        Figs. S3 and S4: (a) Ua=5, nu_h*=0.68  (b) Ua=0.5, nu_h*=0.68
#                      (c) Ua=1, nu_h*=0. (a) and (c) are in the Fig. 4 sweep, so only (b) is
#                      swept here; the three kinograms are 5e5 steps, as in Fig. 4A.
set -euo pipefail
cd "$(dirname "$0")/.."   # the repository root
RAW=raw/out_si   # where the runs go (not in git); see paths.py
make -s
# Streams from 1000 on, clear of the Fig. 4 runs.
jobs=()
stream=1000
sweep() {   # sweep <bundle> <args> <name>: 6 replicas x 5e8 steps
  for r in 0 1 2 3 4 5; do
    stream=$((stream + 1))
    jobs+=("$2 --rep $stream --steps 5e8 --sample 1e4 --out $RAW/$1/sweep/${3}_r$r")
  done
}
kino() {    # kino <bundle> <args> <name> <steps> <sample>
  stream=$((stream + 1))
  jobs+=("$2 --rep $stream --steps $4 --sample $5 --equil 0 --out $RAW/$1/kino/$3")
}

sweep S4S5 "--Ua 0.5 --nuh_star 0.68" Ua0.5_nuh0.68
for run in "5 0.68" "0.5 0.68" "1 0"; do set -- $run
  kino S4S5 "--Ua $1 --nuh_star $2" Ua${1}_nuh$2 5e5 500
done

printf '%s\n' "${jobs[@]}" | xargs -P "${NPROC:-15}" -I{} sh -c './treadmilling_1d {} > /dev/null 2>&1'
echo "all runs done"
