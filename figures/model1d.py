"""Shared helpers for the 1D lattice-model figures (fig4, figS3, figS4).

The data are reduced bundles, one directory per sweep under data/ (default: data/fig4/,
the sweep behind Fig. 4).

Everything is keyed "<Ua>_<nuh>" with %g formatting, e.g. "3_0.68", "0.5_0.68", "0_0".
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import paths as P  # noqa: E402
RING = 120          # circular path assumed for the kinograms, in monomer diameters

_CACHE = {}


def key(ua, nu):
    return f"{ua:g}_{nu:g}"


def load(name="fig4"):
    """Load a reduced bundle; cached, so several figures can share it cheaply."""
    if name in _CACHE:
        return _CACHE[name]
    d = os.path.join(P.DATA, name)
    if not os.path.isdir(d):
        raise SystemExit(f"missing bundle {d} — reduce the sweep into data/ first (analysis/reduce.py)")
    out = {n: np.load(os.path.join(d, n + ".npz"))
           for n in ("kinograms", "traces", "hist_length", "hist_velocity", "gtp")}
    with open(os.path.join(d, "summary.json")) as f:
        out["summary"] = {key(r["Ua"], r["nuh"]): r for r in json.load(f)}
    _CACHE[name] = out
    return out


def get(bundles, what, ua, nu):
    """First bundle that has this point; `bundles` is a list of loaded bundles."""
    k = key(ua, nu)
    for b in bundles:
        if k in (b[what].files if hasattr(b[what], "files") else b[what]):
            return b[what][k]
    raise KeyError(f"{what}[{k}] not in any bundle")


def kinogram(ax, t, unit=1e6, ring=RING):
    """Draw the band the filament occupies on the circular path; time in units of `unit` steps.

    `t` is the (step, x_minus, x_plus) array from a bundle. The filament is a contiguous
    block, so the two ends define the whole of it; wrapping them mod `ring` and filling
    between gives the kinogram.
    """
    img = np.zeros((len(t), ring), dtype=np.uint8)
    for i, (_, xm, xp) in enumerate(t):
        img[i, np.arange(int(xm), int(xp) + 1) % ring] = 1
    ax.imshow(img, origin="lower", aspect="auto", cmap="binary", interpolation="nearest",
              rasterized=True, extent=[-ring / 2, ring / 2, 0.0, t[-1, 0] / unit])
    ax.set_xlim(-ring / 2, ring / 2)


def style(ax, fs=9):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(labelsize=fs - 1, length=2.5, width=0.7, pad=2)
    for sp in ax.spines.values():
        sp.set_linewidth(0.7)


def fit_line(step, pos, burn=0.3):
    """Linear fit over the post-transient part; returns (x, y) to plot and the slope."""
    k = step >= burn * step[-1]
    p = np.polyfit(step[k], pos[k], 1)
    return step[k], np.polyval(p, step[k]), p[0]
