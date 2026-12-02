#!/usr/bin/env python3
"""Figure S5: treadmilling against the hydrolysis rate and the nucleotide replacement rate.

  (a) map of the treadmilling rate -V_t over (U_asym, nu_h*); dots: the nu_h* of the fastest
      treadmilling at each U_asym
  (b) V_t against nu_h* for a few U_asym: the hydrolysis window, which moves to faster hydrolysis
      as U_asym grows; dotted: the two nu_h* of Fig. 4
  (c) V_t against U_asym at nu_h* = 0.68 for nu_r/nu_h = 0 (no exchange inside the filament), 1, 3 (the paper) and 10
  (d) V_t against nu_h* at U_asym = 3 for the same four ratios

DATA. (a), (b): data/grid.csv (scripts/run_grid.sh, analysis/reduce_grid.py).
(c), (d): data/nur.csv (scripts/run_nur.sh, analysis/reduce_nur.py); drawn when present.

usage:  python3 figS5.py      (plain python3: see README)
Output: output/figS5.pdf; a preview goes to output/preview/
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))   # the repository root, for paths.py
import paths as P  # noqa: E402
import model1d as M  # noqa: E402

FS = 9
GRID = os.path.join(P.DATA, "grid.csv")
NUR = os.path.join(P.DATA, "nur.csv")
UA_LINES = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0]
NUR_COLORS = {0.0: "#2ca02c", 1.0: "#1f4fd8", 3.0: "black", 10.0: "#d62728"}
UNIT = r"mon./$10^6$ MC steps"
K = 1.0                      # the runs give rates per 1e6 steps, as in Fig. 4 of the main text


def read(path):
    with open(path) as fp:
        rows = list(csv.DictReader(fp))
    return [{k: (v if k == "sweep" else float(v)) for k, v in r.items()} for r in rows]


def nur_label(r):
    return rf"$\nu_r/\nu_h={r:g}$ ({100 * r / (1 + r):.0f}% GTP)"


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "DejaVu Sans"})

    g = read(GRID)
    uas = np.array(sorted({r["Ua"] for r in g}))
    nus = np.array(sorted({r["nuh"] for r in g if r["nuh"] > 0}))
    V = {(r["Ua"], r["nuh"]): r for r in g}

    fig = plt.figure(figsize=(7.0, 5.4), dpi=300)
    axa = fig.add_axes([0.095, 0.585, 0.32, 0.375])
    cax = fig.add_axes([0.425, 0.585, 0.014, 0.375])
    axb = fig.add_axes([0.655, 0.585, 0.33, 0.375])
    axc = fig.add_axes([0.125, 0.085, 0.315, 0.375])
    axd = fig.add_axes([0.655, 0.085, 0.33, 0.375])

    # (a) the map
    Z = np.array([[max(-K * V[(ua, nu)]["rate"], 1.0) for nu in nus] for ua in uas])
    lx = np.log10(nus)
    ex = np.concatenate([[lx[0] - (lx[1] - lx[0]) / 2], (lx[1:] + lx[:-1]) / 2, [lx[-1] + (lx[-1] - lx[-2]) / 2]])
    ey = np.concatenate([[uas[0] - 0.125], (uas[1:] + uas[:-1]) / 2, [uas[-1] + 0.125]])
    pm = axa.pcolormesh(10 ** ex, ey, Z, norm=LogNorm(vmin=1.0, vmax=Z.max()), cmap="viridis", shading="flat")
    best = [(ua, nus[np.argmax([-V[(ua, nu)]["rate"] for nu in nus])]) for ua in uas if ua > 0]
    axa.plot([b for _, b in best], [a for a, _ in best], "o", ms=3, mfc="white", mec="black", mew=0.5)
    axa.set_xscale("log")
    axa.set_xlabel(r"$\nu_h^*$", fontsize=FS)
    axa.set_ylabel(r"$U_{asym}$", fontsize=FS)
    axa.tick_params(labelsize=FS - 1)
    cb = fig.colorbar(pm, cax=cax)
    cb.set_label(r"$-V_t$ (" + UNIT + ")", fontsize=FS - 1)
    cb.ax.tick_params(labelsize=FS - 2)

    # (b) the hydrolysis window
    cmap = plt.get_cmap("plasma")
    for k, ua in enumerate(UA_LINES):
        r = [V[(ua, nu)] for nu in nus]
        axb.errorbar(nus, [K * x["rate"] for x in r], yerr=[K * x["rate_err"] for x in r], color=cmap(0.85 * k / (len(UA_LINES) - 1)),
                     lw=0.9, marker="o", ms=2, elinewidth=0.6, label=rf"$U_{{asym}}={ua:g}$")
    for nu in (0.34, 0.68):
        axb.axvline(nu, color="0.6", lw=0.6, ls=":")
    axb.axhline(0, color="0.7", lw=0.6)
    axb.set_xscale("log")
    axb.set_xlabel(r"$\nu_h^*$", fontsize=FS)
    axb.set_ylabel(r"$V_t$ (" + UNIT + ")", fontsize=FS)
    axb.legend(fontsize=FS - 2, frameon=False, loc="lower left")

    # (c), (d) the replacement rate
    if os.path.exists(NUR):
        n = read(NUR)
        for ratio, col in NUR_COLORS.items():
            a = sorted((r for r in n if r["sweep"] == "A" and r["nur"] == ratio), key=lambda r: r["Ua"])
            b = sorted((r for r in n if r["sweep"] == "B" and r["nur"] == ratio), key=lambda r: r["nuh"])
            axc.errorbar([r["Ua"] for r in a], [K * r["rate"] for r in a], yerr=[K * r["rate_err"] for r in a], color=col,
                         lw=0.9, marker="o", ms=2.5, elinewidth=0.6, label=nur_label(ratio))
            axd.errorbar([r["nuh"] for r in b], [K * r["rate"] for r in b], yerr=[K * r["rate_err"] for r in b], color=col,
                         lw=0.9, marker="o", ms=2.5, elinewidth=0.6, label=nur_label(ratio))
        axc.legend(fontsize=FS - 2, frameon=False, loc="lower left")
    axc.axhline(0, color="0.7", lw=0.6)
    axc.set_xlabel(r"$U_{asym}$", fontsize=FS)
    axc.set_ylabel(r"$V_t$ (" + UNIT + ")", fontsize=FS)
    axc.text(1.0, 1.02, r"$\nu_h^*=0.68$", transform=axc.transAxes, ha="right", va="bottom", fontsize=FS - 1)
    axd.axhline(0, color="0.7", lw=0.6)
    axd.set_xscale("log")
    axd.set_xlabel(r"$\nu_h^*$", fontsize=FS)
    axd.set_ylabel(r"$V_t$ (" + UNIT + ")", fontsize=FS)
    axd.text(1.0, 1.02, r"$U_{asym}=3$", transform=axd.transAxes, ha="right", va="bottom", fontsize=FS - 1)

    for ax in (axb, axc, axd):
        M.style(ax, FS)
    for lab, x, y in (("a", 0.005, 0.99), ("b", 0.545, 0.99), ("c", 0.005, 0.49), ("d", 0.545, 0.49)):
        fig.text(x, y, f"({lab})", fontsize=FS + 1, fontweight="bold", va="top")
    P.save(fig, "figS5")


if __name__ == "__main__":
    main()
