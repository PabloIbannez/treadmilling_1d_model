#!/usr/bin/env python3
"""Reduce the runs of run_fig4.sh to the compact bundle the paper's Fig. 4 is drawn from.

The bundle is keyed "<Ua>_<nuh>" (e.g. "3_0.68"):
  summary.json      per point: drift + error (8 segments x replicas), mean length, sd
  kinograms.npz     (step, x_minus, x_plus) from the short, finely sampled kinogram run
  traces.npz        (step, filament centre), replica 0, thinned to ~3000 rows;
                    "<key>_zoom" holds a 2e6-step stretch at full sampling
  hist_length.npz   (bin centre, density), replicas pooled, length in monomers
  hist_velocity.npz (bin centre, density), replicas pooled, 1e6-step window
  gtp.npz           (distance, from_plus, from_minus), averaged over replicas

usage:  python3 reduce.py [SRC_DIR] [DST_DIR]      (defaults: raw/out_fig4 -> data/fig4)
"""
import glob
import json
import os
import re
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # the repository root
import paths as P  # noqa: E402
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(P.RAW, "out_fig4")
DST = sys.argv[2] if len(sys.argv) > 2 else P.FIG4
BURN = 0.3          # fraction of each run discarded as transient
NSEG = 8            # segments per replica, for the error bar
VWIN = 1e6          # window for the velocity histogram, in MC steps

key = lambda ua, nu: f"{ua:g}_{nu:g}"  # noqa: E731
os.makedirs(DST, exist_ok=True)


def read_traj(path):
    return np.genfromtxt(path, delimiter=",", names=True)


runs = defaultdict(list)
for d in sorted(glob.glob(os.path.join(SRC, "sweep", "Ua*_nuh*_r*"))):
    m = re.search(r"Ua(-?[\d.]+)_nuh([\d.]+)_r(\d+)$", d)
    runs[(float(m.group(1)), float(m.group(2)))].append((int(m.group(3)), d))

summary, traces, hl, hv, gtp = [], {}, {}, {}, {}
for (ua, nu) in sorted(runs):
    k = key(ua, nu)
    rates, lengths, vels, profiles = [], [], [], []
    for rep, d in sorted(runs[(ua, nu)]):
        t = read_traj(os.path.join(d, "traj.csv"))
        b = t[int(BURN * len(t)):]
        s, c = b["step"], 0.5 * (b["x_plus"] + b["x_minus"])
        for j in range(NSEG):
            a, z = j * len(b) // NSEG, (j + 1) * len(b) // NSEG
            rates.append(np.polyfit(s[a:z], c[a:z], 1)[0] * 1e6)
        lengths.append(b["nbonds"] + 1)
        dt = s[1] - s[0]
        lag = max(1, int(VWIN / dt))
        vels.append((c[lag:] - c[:-lag]) / (lag * dt) * 1e6)
        g = np.genfromtxt(os.path.join(d, "gtp_profile.csv"), delimiter=",", names=True)
        profiles.append(np.column_stack([g["k"], g["gtp_from_plus"], g["gtp_from_minus"]]))
        if rep == 0:
            n = max(1, len(t) // 3000)
            cen = 0.5 * (t["x_minus"] + t["x_plus"])
            traces[k] = np.column_stack([t["step"][::n], cen[::n]])
            z = (t["step"] >= 0.5 * t["step"][-1]) & (t["step"] < 0.5 * t["step"][-1] + 2e6)
            traces[k + "_zoom"] = np.column_stack([t["step"][z], cen[z]])

    r = np.asarray(rates)
    L, V = np.concatenate(lengths), np.concatenate(vels)
    summary.append(dict(Ua=ua, nuh=nu, n_rep=len(runs[(ua, nu)]),
                        rate=float(r.mean()), rate_err=float(r.std(ddof=1) / np.sqrt(len(r))),
                        length=float(L.mean()), length_sd=float(L.std())))
    e = np.arange(L.min() - .5, L.max() + 1.5)
    hl[k] = np.column_stack([0.5 * (e[1:] + e[:-1]), np.histogram(L, bins=e, density=True)[0]])
    lo, hi = np.percentile(V, [0.15, 99.85])
    e = np.linspace(lo, hi, 61)
    hv[k] = np.column_stack([0.5 * (e[1:] + e[:-1]), np.histogram(V, bins=e, density=True)[0]])
    gtp[k] = np.mean(profiles, axis=0)
    print(f"  {k:8s} rate = {r.mean():9.2f} +- {r.std(ddof=1) / np.sqrt(len(r)):6.2f}   "
          f"<N> = {L.mean():6.2f}  sd {L.std():5.2f}", flush=True)

kino = {}
for d in sorted(glob.glob(os.path.join(SRC, "kino", "Ua*_nuh*"))):
    m = re.search(r"Ua(-?[\d.]+)_nuh([\d.]+)$", d)
    t = read_traj(os.path.join(d, "traj.csv"))
    kino[key(float(m.group(1)), float(m.group(2)))] = np.column_stack(
        [t["step"], t["x_minus"], t["x_plus"]])

np.savez_compressed(os.path.join(DST, "kinograms.npz"), **kino)
np.savez_compressed(os.path.join(DST, "traces.npz"), **traces)
np.savez_compressed(os.path.join(DST, "hist_length.npz"), **hl)
np.savez_compressed(os.path.join(DST, "hist_velocity.npz"), **hv)
np.savez_compressed(os.path.join(DST, "gtp.npz"), **gtp)
with open(os.path.join(DST, "summary.json"), "w") as f:
    json.dump(summary, f, indent=1)
print(f"{SRC} -> {DST}: {len(summary)} points, {len(kino)} kinograms, "
      f"{sum(os.path.getsize(os.path.join(DST, f)) for f in os.listdir(DST)) / 1e3:.0f} kB")
