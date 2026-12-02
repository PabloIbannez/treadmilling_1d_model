#!/usr/bin/env python3
"""Figure 4: treadmilling in the 1D lattice model with reservoir baths.

  A  left: kinograms (3 x 3) for U_a = 0, 1, 3 (rows) and three nu_h* (columns)
     right-top: mean treadmilling rate vs U_a, with error bars;  right-bottom: mean length
  B  analysis of the U_a = 3 runs: (a) mean position with linear fits,
     (b) length histograms, (c) velocity histograms with the mean rates (dashed),
     (d) GTP proportion in the bonds vs distance to the - and + ends; laid out as (a) (b) on top, (c) (d) below

DATA. data/fig4/, reduced from the sweep of scripts/run_fig4.sh: 6 replicas x 5e8 MC steps
per (U_a, nu_h*) point, plus short finely sampled runs (5e5 steps) for the kinograms, so that the
filament goes round the 120-site ring a readable number of times.
The axes are scaled from the data.

usage:  python3 fig4.py      (plain python3: see README)
Output: output/fig4.pdf; a preview goes to output/preview/
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))   # the repository root, for paths.py
import paths as P  # noqa: E402
import model1d as M  # noqa: E402
from annot import check_overlaps  # noqa: E402

NU_COLORS = {0.0: "#d62728", 0.34: "#2ca02c", 0.68: "#1f4fd8"}
FS = 9
NU = r"$\nu_h^*$"
UA_ROWS, NU_COLS = (0, 1, 3), (0.0, 0.34, 0.68)


def pad(lo, hi, f=0.08):
    d = (hi - lo) * f
    return lo - d, hi + d


def panel_a(fig, box, D):
    x0, y0, w, h = box
    kw, kh, gx, gy = 0.135 * w, 0.24 * h, 0.016 * w, 0.035 * h
    kx0, ky0 = x0 + 0.075 * w, y0 + 0.13 * h
    for r, ua in enumerate(UA_ROWS):
        for c, nu in enumerate(NU_COLS):
            ax = fig.add_axes([kx0 + c * (kw + gx), ky0 + (2 - r) * (kh + gy), kw, kh])
            t = D["kinograms"][M.key(ua, nu)]
            M.kinogram(ax, t)
            T = float(f"{t[-1, 0] / 1e6:.1g}")     # 499500 steps -> 0.5
            ax.set_ylim(0, T)
            M.style(ax, FS)
            ax.set_xticks([-40, 0, 40]); ax.set_yticks([0, T / 2, T])   # +-40: +-50 labels touch between panels
            ax.set_yticklabels([f"{0:g}", f"{T / 2:g}", f"{T:g}"])
            if r < 2:
                ax.set_xticklabels([])
            if c < 2:
                ax.set_yticklabels([])
            else:
                ax.yaxis.tick_right()
                ax.spines["right"].set_visible(True); ax.spines["left"].set_visible(False)
            if r == 0:
                ax.set_title(NU + f"$={nu:g}$", fontsize=FS, pad=3)
            if c == 0:
                ax.set_ylabel(f"$U_{{asym}}={ua}$", fontsize=FS, labelpad=3)
            if r == 2 and c == 1:
                ax.set_xlabel("filament position", fontsize=FS, labelpad=2)
            if r == 1 and c == 2:
                ax.yaxis.set_label_position("right")
                ax.set_ylabel(r"time ($10^6$ MC steps)", fontsize=FS, labelpad=4)

    uas = sorted({D["summary"][k]["Ua"] for k in D["summary"]})

    # --- right-top: treadmilling rate vs U_a ---------------------------------
    rx0, rw = x0 + 0.775 * w, 0.215 * w
    ax = fig.add_axes([rx0, y0 + 0.47 * h, rw, 0.47 * h])
    lo, hi = 0.0, 0.0
    for nu in NU_COLS:
        s = [D["summary"][M.key(u, nu)] for u in uas]
        v = [q["rate"] for q in s]
        ax.errorbar(uas, v, yerr=[q["rate_err"] for q in s], fmt="-o",
                    color=NU_COLORS[nu], ms=3.2, lw=1.0, elinewidth=0.8, capsize=1.5)
        lo, hi = min(lo, min(v)), max(hi, max(v))
    ax.set_xlim(-0.2, 5.4); ax.set_ylim(*pad(lo, hi)); ax.set_xticks(range(6))
    ax.axhline(0, color="0.7", lw=0.6, zorder=0)
    M.style(ax, FS)
    ax.set_ylabel("treadmilling rate\n" + r"(mon./$10^6$ MC steps)", fontsize=FS - 0.5, labelpad=2)
    ax.set_xticklabels([])
    # labels in the free space next to each curve, placed from the data
    r = lambda u, nu: D["summary"][M.key(u, nu)]["rate"]  # noqa: E731
    span = hi - lo
    for (xt, yt, va), nu in (((3.6, -0.08 * span, "top"), 0.0),
                             ((2.3, r(2, 0.34) + 0.08 * span, "bottom"), 0.34),
                             ((0.15, r(3, 0.68), "center"), 0.68)):
        ax.text(xt, yt, NU + f"$={nu:g}$", fontsize=FS - 1, color=NU_COLORS[nu],
                ha="left", va=va)

    # --- right-bottom: mean length vs U_a ------------------------------------
    ax = fig.add_axes([rx0, y0 + 0.13 * h, rw, 0.27 * h])
    nu = max(NU_COLS)
    L = [D["summary"][M.key(u, nu)]["length"] for u in uas]
    ax.plot(uas, L, "-s", color=NU_COLORS[nu], ms=3.0, lw=1.0)
    ax.set_xlim(-0.2, 5.4); ax.set_ylim(*pad(min(L), max(L), 0.3)); ax.set_xticks(range(6))
    M.style(ax, FS)
    ax.set_xlabel(r"$U_{asym}$", fontsize=FS, labelpad=1)
    ax.set_ylabel(r"length $N$ (bonds)", fontsize=FS - 0.5, labelpad=2)
    ax.text(0.62, 0.12, NU + f"$={nu:g}$", transform=ax.transAxes, ha="left",
            fontsize=FS - 1, color=NU_COLORS[nu])


def panel_b(fig, box, D, ua=3):
    x0, y0, w, h = box
    pw, ph = 0.36 * w, 0.33 * h
    cols = (x0 + 0.13 * w, x0 + 0.62 * w)
    rows = (y0 + 0.59 * h, y0 + 0.13 * h)

    def sub(ci, ri, label):
        ax = fig.add_axes([cols[ci], rows[ri], pw, ph])
        M.style(ax, FS)
        ax.text(-0.02, 1.03, label, transform=ax.transAxes, fontsize=FS, va="bottom",
                ha="right", fontweight="bold")
        return ax

    # --- (a) mean position and linear fits ---------------------------------
    ax = sub(0, 0, "(a)")
    for nu in NU_COLS:
        t = D["traces"][M.key(ua, nu)]
        ax.plot(t[:, 0] / 1e6, t[:, 1] / 1e5, color=NU_COLORS[nu], lw=1.1)
        k = t[:, 0] >= 0.3 * t[-1, 0]
        p = np.polyfit(t[k, 0], t[k, 1], 1)
        ax.plot(t[k, 0] / 1e6, np.polyval(p, t[k, 0]) / 1e5, color="black", lw=0.5)
    ax.set_xlim(0, t[-1, 0] / 1e6)
    ax.set_xlabel(r"time ($10^6$ MC steps)", fontsize=FS, labelpad=1)
    ax.set_ylabel(r"mean position ($10^5$)", fontsize=FS, labelpad=1)

    # --- (d) GTP proportion, broken axis: (-) end 0..6 | … | (+) end 4..0 -----
    ax = sub(1, 1, "(d)")
    for nu in NU_COLS:
        g = D["gtp"][M.key(ua, nu)]          # distance, from_plus, from_minus
        ax.plot(g[:7, 0], g[:7, 2], color=NU_COLORS[nu], lw=1.1)
        ax.plot(16 - g[:5, 0], g[:5, 1], color=NU_COLORS[nu], lw=1.1)
    ax.axhline(0.75, color="0.7", lw=0.6, ls=(0, (1, 2)), zorder=0)
    ax.set_xlim(0, 16); ax.set_ylim(0.72, 1.04)
    ax.set_xticks(list(range(0, 7)) + [7, 11] + list(range(12, 17)))
    ax.set_xticklabels([str(t) for t in range(0, 7)] + ["…", "…"]
                       + [str(16 - t) for t in range(12, 17)])
    ax.set_xlabel("distance to filament end", fontsize=FS, labelpad=1)
    ax.set_ylabel("GTP proportion in bond", fontsize=FS, labelpad=1)
    ax.text(4.2, 0.86, "down end", fontsize=FS - 1, ha="left")
    ax.text(15.2, 0.93, "up end", fontsize=FS - 1, ha="right")

    # --- (b) length histograms -----------------------------------------------
    ax = sub(1, 0, "(b)")
    lo, hi = 1e9, 0
    for nu in NU_COLS:
        d = D["hist_length"][M.key(ua, nu)]
        ax.plot(d[:, 0], d[:, 1], color=NU_COLORS[nu], lw=1.3)
        m = d[:, 1] > 1e-3 * d[:, 1].max()
        lo, hi = min(lo, d[m, 0].min()), max(hi, d[m, 0].max())
    ax.set_xlim(lo, hi)
    ax.set_xlabel(r"length $N$ (bonds)", fontsize=FS, labelpad=1)
    ax.set_ylabel("length distribution", fontsize=FS, labelpad=1)

    # --- (c) velocity histograms and mean rates ------------------------------
    ax = sub(0, 1, "(c)")
    lo, hi = 0, 0
    for nu in NU_COLS:
        d = D["hist_velocity"][M.key(ua, nu)]
        ax.plot(d[:, 0], d[:, 1] * 1e3, color=NU_COLORS[nu], lw=1.3)
        ax.axvline(D["summary"][M.key(ua, nu)]["rate"], color=NU_COLORS[nu],
                   lw=1.0, ls=(0, (4, 2)))
        lo, hi = min(lo, d[0, 0]), max(hi, d[-1, 0])
    ax.set_xlim(lo, hi)
    ax.set_xlabel(r"$10^{-6}$ monomers/MC step", fontsize=FS, labelpad=1)
    ax.set_ylabel(r"velocity distr. ($10^{-3}$)", fontsize=FS, labelpad=1)
    for k, nu in enumerate(NU_COLS):   # in the gap between the (+) and the zero peaks
        ax.text(0.52, 0.95 - 0.12 * k, NU + f"$={nu:g}$", transform=ax.transAxes,
                fontsize=FS - 1, va="top", ha="left", color=NU_COLORS[nu])


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "DejaVu Sans"})
    D = M.load("fig4")
    # A above B, at the text width of the journal (153 mm), so that the fonts are printed at their size
    fig = plt.figure(figsize=(6.02, 7.1), dpi=300)
    split = 0.505
    panel_a(fig, (0.0, split, 1.0, 1 - split), D)
    panel_b(fig, (0.0, 0.0, 1.0, split), D)
    fig.add_artist(plt.Line2D([0, 1], [split, split], color="black", lw=1.0,
                              solid_capstyle="butt"))
    fig.text(0.005, 0.995, "A", fontsize=14, fontweight="bold", va="top")
    fig.text(0.005, split - 0.007, "B", fontsize=14, fontweight="bold", va="top")
    print(f"overlap check: {check_overlaps(fig, {})} problem(s)")
    P.save(fig, "fig4")


if __name__ == "__main__":
    main()
