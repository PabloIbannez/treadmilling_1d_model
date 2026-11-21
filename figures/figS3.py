#!/usr/bin/env python3
"""Figure S3: unwrapped mean position of the filament against time, for three runs.

  (a) U_a = 5,   nu_h* = 0.68   strong asymmetry  -> fast treadmilling
  (b) U_a = 0.5, nu_h* = 0.68   weak asymmetry    -> slow treadmilling
  (c) U_a = 1,   nu_h* = 0      no hydrolysis     -> unbiased random walk

(c) is the control the argument rests on: the asymmetry alone, which makes events at the (-)
end e^{U_a} times more frequent, produces no net motion. Dashed lines are linear fits over the
post-transient part; the inset shows (b) and (c) on a finer scale. The legend gives the mean
rate over the 6 replicas of each point.

DATA. (a) and (c) are points of the Fig. 4 sweep, data/fig4/; (b) is in data/figS3_S4/,
from scripts/run_si.sh. Replica 0 of each, 5e8 MC steps.

usage:  python3 figS3.py      (plain python3: see README)
Output: output/figS3.pdf; a preview goes to output/preview/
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
# (label, U_a, nu_h*, colour) — colours follow the original figure: (a) black, (b) red, (c) blue
RUNS = [("a", 5.0, 0.68, "black"),
        ("b", 0.5, 0.68, "#d62728"),
        ("c", 1.0, 0.0, "#1f4fd8")]


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "DejaVu Sans"})

    bundles = [M.load("figS3_S4"), M.load("fig4")]
    fig = plt.figure(figsize=(5.0, 3.6), dpi=300)
    ax = fig.add_axes([0.13, 0.135, 0.84, 0.845])
    ins = fig.add_axes([0.235, 0.215, 0.29, 0.26])     # the free triangle below (a)

    legend = []
    for lab, ua, nu, col in RUNS:
        t = M.get(bundles, "traces", ua, nu)
        xf, yf, _ = M.fit_line(t[:, 0], t[:, 1])
        ax.plot(t[:, 0] / 1e6, t[:, 1] / 1e5, color=col, lw=0.9)
        ax.plot(xf / 1e6, yf / 1e5, color="0.45", lw=0.7, ls=(0, (4, 2)))
        if lab != "a":
            ins.plot(t[:, 0] / 1e6, t[:, 1] / 1e3, color=col, lw=0.7)
            ins.plot(xf / 1e6, yf / 1e3, color="0.45", lw=0.6, ls=(0, (4, 2)))
        s = M.get(bundles, "summary", ua, nu)
        legend.append((f"({lab}) $U_{{asym}}={ua:g}$, " + rf"$\nu_h^*={nu:g}$:  "
                       + f"${s['rate']:.0f}\\pm{s['rate_err']:.0f}$", col))

    M.style(ax, FS)
    ax.set_xlim(0, t[-1, 0] / 1e6)
    ax.set_xlabel(r"time ($10^6$ MC steps)", fontsize=FS, labelpad=2)
    ax.set_ylabel(r"unwrapped mean position ($10^5$ monomers)", fontsize=FS, labelpad=3)
    ax.axhline(0, color="0.8", lw=0.6, zorder=0)

    M.style(ins, FS - 1.5)
    ins.set_xlim(0, t[-1, 0] / 1e6)
    ins.axhline(0, color="0.8", lw=0.5, zorder=0)
    ins.set_ylabel(r"($10^3$)", fontsize=FS - 2, labelpad=1)
    ins.text(0.04, 0.06, "(b), (c)", transform=ins.transAxes, fontsize=FS - 2,
             ha="left", va="bottom")

    ax.text(0.47, 0.64, "rate, monomers / $10^6$ MC steps", transform=ax.transAxes,
            fontsize=FS - 2, va="bottom", color="0.3")
    for i, (s, col) in enumerate(reversed(legend)):
        ax.text(0.47, 0.70 + 0.065 * i, s, transform=ax.transAxes, fontsize=FS - 1.5,
                va="bottom", color=col)

    print(f"overlap check: {check_overlaps(fig, {})} problem(s)")
    P.save(fig, "figS3")


if __name__ == "__main__":
    main()
