#!/usr/bin/env python3
"""Collect the runs of run_nur.sh into data/nur.csv, one row per (sweep, nu_r/nu_h, Ua, nu_h*).

Columns as in grid.csv: rate, rate_err (monomers per 1e6 MC steps), length, length_sd, x_plus,
x_minus (GTP fraction of the terminal bond at each end), plus the sweep (A or B) and nur.
The parameters are read from each run's info.txt.

usage:  python3 reduce_nur.py [SRC_DIR] [OUT_CSV]     (defaults: raw/out_nur, data/nur.csv)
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
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(P.RAW, "out_nur")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(P.DATA, "nur.csv")


def read_kv(path):
    with open(path) as fp:
        return dict(re.findall(r"^(\w+) = (\S+)", fp.read(), re.M))


runs = defaultdict(list)
for d in sorted(glob.glob(os.path.join(SRC, "[AB]_nur*"))):
    p = os.path.join(d, "summary.txt")
    s = read_kv(p) if os.path.exists(p) else {}
    if s.get("finished") != "1":
        continue
    info = read_kv(os.path.join(d, "info.txt"))
    key = (os.path.basename(d)[0], float(info["nur_ratio"]), float(info["Ua"]), float(info["nuh_star"]))
    g = np.genfromtxt(os.path.join(d, "gtp_profile.csv"), delimiter=",", names=True)
    runs[key].append((s, g))

cols = ["sweep", "nur", "Ua", "nuh", "n_rep", "rate", "rate_err", "length", "length_sd", "x_plus", "x_minus"]
with open(OUT, "w", newline="") as fp:
    w = csv.writer(fp)
    w.writerow(cols)
    for key in sorted(runs):
        rs = runs[key]
        v = np.array([float(s["velocity"]) for s, _ in rs])
        e = np.array([float(s["velocity_err"]) for s, _ in rs])
        L = np.array([float(s["mean_nbonds"]) for s, _ in rs])
        Ls = np.array([float(s["std_nbonds"]) for s, _ in rs])
        xp = np.mean([g["gtp_from_plus"][0] for _, g in rs])
        xm = np.mean([g["gtp_from_minus"][0] for _, g in rs])
        w.writerow([*key, len(rs), v.mean(), np.sqrt((e ** 2).sum()) / len(rs), L.mean(), Ls.mean(), xp, xm])
print(f"{len(runs)} points -> {OUT}")
