#!/usr/bin/env python3
"""Figure S4: kinograms of the three runs of Figure S3.

The filament position is wrapped in a circle of 120 monomers, to represent the spontaneous
curvature of a filament anchored to the membrane.

  (a) U_a = 5,   nu_h* = 0.68     (b) U_a = 0.5, nu_h* = 0.68     (c) U_a = 1, nu_h* = 0

Read side by side: (a) drifts steadily, (b) drifts slowly, and (c) wanders with no bias at all
despite its asymmetry.

DATA. data/figS3_S4/, from scripts/run_si.sh: one 5e5-step run per point, sampled every
500 steps, as for the kinograms of Fig. 4A.

usage:  python3 figS4.py      (plain python3: see README)
Output: output/figS4.pdf; a preview goes to output/preview/
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))   # the repository root, for paths.py
import paths as P  # noqa: E402
import model1d as M  # noqa: E402
from annot import check_overlaps  # noqa: E402

FS = 9
RUNS = [("a", 5.0, 0.68), ("b", 0.5, 0.68), ("c", 1.0, 0.0)]


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "DejaVu Sans"})

    D = M.load("figS3_S4")
    fig = plt.figure(figsize=(6.2, 3.2), dpi=300)
    w, h, gap, x0 = 0.25, 0.74, 0.045, 0.085

    for i, (lab, ua, nu) in enumerate(RUNS):
        ax = fig.add_axes([x0 + i * (w + gap), 0.155, w, h])
        t = D["kinograms"][M.key(ua, nu)]
        M.kinogram(ax, t)
        T = float(f"{t[-1, 0] / 1e6:.1g}")     # 499500 steps -> 0.5
        ax.set_ylim(0, T)
        M.style(ax, FS)
        ax.set_xticks([-50, 0, 50])
        ax.set_yticks([0, T / 2, T])
        ax.set_title(f"({lab})  " + rf"$U_{{asym}}={ua:g}$, $\nu_h^*={nu:g}$", fontsize=FS - 0.5, pad=4)
        if i == 0:
            ax.set_yticklabels([f"{0:g}", f"{T / 2:g}", f"{T:g}"])
            ax.set_ylabel(r"time ($10^6$ MC steps)", fontsize=FS, labelpad=3)
        else:
            ax.set_yticklabels([])
        if i == 1:
            ax.set_xlabel("filament position", fontsize=FS, labelpad=2)

    print(f"overlap check: {check_overlaps(fig, {})} problem(s)")
    P.save(fig, "figS4")


if __name__ == "__main__":
    main()
