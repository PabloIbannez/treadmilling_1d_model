#!/usr/bin/env python3
"""Collect the runs of run_grid.sh into one table, grid.csv, one row per (Ua, nu_h*).

Columns: Ua, nuh, n_rep, rate, rate_err (monomers per 1e6 MC steps; mean over replicas,
error from the block errors of each run), length, length_sd (monomers), x_plus, x_minus
(GTP fraction of the terminal bond at each end), and the per-step event rates at both
ends.

usage:  python3 reduce_grid.py [SRC_DIR] [OUT_CSV]     (defaults: raw/out_grid, data/grid.csv)
"""
import csv
import glob
import os
import re
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # the repository root
import paths as P  # noqa: E402
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(P.RAW, "out_grid")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(P.DATA, "grid.csv")


def read_kv(path):
    with open(path) as fp:
        return dict(re.findall(r"^(\w+) = (\S+)", fp.read(), re.M))


runs = defaultdict(list)
for d in sorted(glob.glob(os.path.join(SRC, "Ua*_nuh*_r*"))):
    m = re.search(r"Ua([\d.]+)_nuh([\d.e+-]+)_r(\d+)$", d)
    p = os.path.join(d, "summary.txt")
    s = read_kv(p) if os.path.exists(p) else {}
    if s.get("finished") != "1":       # still running, or not started
        continue
    g = np.genfromtxt(os.path.join(d, "gtp_profile.csv"), delimiter=",", names=True)
    runs[(float(m.group(1)), float(m.group(2)))].append((s, g))

cols = ["Ua", "nuh", "n_rep", "rate", "rate_err", "length", "length_sd",
        "x_plus", "x_minus", "rate_poly_minus", "rate_depoly_minus",
        "rate_poly_plus", "rate_depoly_plus"]
rows = []
for (ua, nu), rs in sorted(runs.items()):
    f = lambda k: np.array([float(s[k]) for s, _ in rs])  # noqa: E731
    v, e = f("velocity"), f("velocity_err")
    row = dict(Ua=ua, nuh=nu, n_rep=len(rs), rate=v.mean(),
               rate_err=np.sqrt(np.sum(e ** 2)) / len(rs),
               length=f("mean_nbonds").mean() + 1, length_sd=f("std_nbonds").mean(),
               x_plus=np.mean([g["gtp_from_plus"][0] for _, g in rs]),
               x_minus=np.mean([g["gtp_from_minus"][0] for _, g in rs]))
    for k in cols[9:]:
        row[k] = f(k).mean() / 1e6          # summary.txt gives them per 1e6 steps
    rows.append(row)

with open(OUT, "w", newline="") as fp:
    w = csv.DictWriter(fp, fieldnames=cols)
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k]) for k in cols})
print(f"{SRC} -> {OUT}: {len(rows)} points from {sum(len(v) for v in runs.values())} runs")
