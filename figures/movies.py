#!/usr/bin/env python3
"""Supplementary Movies S1-S3: the three runs of the kinograms of Figure S4, on their circular path.

  S1: U_a = 5, nu_h* = 0.68     S2: U_a = 0.5, nu_h* = 0.68     S3: U_a = 1, nu_h* = 0

Left, the filament on the circle of 120 monomers: each monomer is coloured by the nucleotide of its bond
towards the (+) end, with the down (-) end in blue and the up (+) end in orange. Increasing positions run
anticlockwise. Right, the kinogram of the same run, drawn as the time advances.

DATA. The kinogram runs of scripts/run_si.sh do not store the nucleotides, so each one is repeated here with
the same random stream and with snapshots, into raw/movies/ (not in git). Its traj.csv has to be identical to
that of the original run, kept in data/movie_runs/, so the movie shows the very trajectory of Figure S4.

usage:  python3 movies.py [--force]      (plain python3, --force repeats the runs)
Output: output/movies/MovieS{1,2,3}.{mp4,gif} (MP4 with H.264, through ffmpeg); the middle frame of each goes to
output/preview/
"""
import filecmp
import multiprocessing
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))   # the repository root, for paths.py
import paths as P  # noqa: E402
import model1d as M  # noqa: E402

RUNS = [("S1", 5.0, 0.68), ("S2", 0.5, 0.68), ("S3", 1.0, 0.0)]
BINARY = P.BINARY
REF = os.path.join(P.DATA, "movie_runs")            # the original kinogram runs: info.txt, traj.csv
RAW = os.path.join(P.RAW, "movies")
OUT = os.path.join(P.OUTPUT, "movies")
STRIDE = 2            # one snapshot in 2: a frame every 1000 MC steps
FRAME_MS = 50         # 20 frames per second, so 25 s per movie
HOLD_MS = 1500        # the last frame stays this long
FS = 9
GTP, GDP, TRACK = "#1f1f1f", "#a3a3a3", "#efefef"
MINUS, PLUS = "#1f6fd8", "#f28e1c"


def info(path):
    with open(path) as f:
        return dict(l.split(" = ", 1) for l in f.read().splitlines() if " = " in l and not l.startswith("#"))


def simulate(ua, nu, force):
    """Repeat a kinogram run with snapshots and check that it is the same trajectory; return its directory."""
    name = f"Ua{ua:g}_nuh{nu:g}"
    ref, out = os.path.join(REF, name), os.path.join(RAW, name)
    cfg = info(os.path.join(ref, "info.txt"))
    if force or not os.path.exists(os.path.join(out, "snapshots.bin")):
        os.makedirs(out, exist_ok=True)
        subprocess.run([BINARY, "--Ua", f"{ua:g}", "--nuh_star", f"{nu:g}", "--rep", cfg["rep"], "--seed", cfg["seed"],
                        "--steps", cfg["steps"], "--sample", cfg["sample"], "--equil", "0",
                        "--snap_every", cfg["sample"], "--out", out], check=True, stdout=subprocess.DEVNULL)
    if not filecmp.cmp(os.path.join(ref, "traj.csv"), os.path.join(out, "traj.csv"), shallow=False):
        raise SystemExit(f"{name}: the repeated run differs from the kinogram of Figure S4")
    return out, int(cfg["Lp"])


def render(job):
    lab, ua, nu, out, lp = job
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "DejaVu Sans"})

    snaps = np.fromfile(os.path.join(out, "snapshots.bin"),
                        dtype=[("step", "<i8"), ("offset", "<i8"), ("pol", "u1", lp)])
    traj = np.loadtxt(os.path.join(out, "traj.csv"), delimiter=",", skiprows=1, usecols=(0, 1, 2), dtype=np.int64)
    assert len(snaps) == len(traj) and (snaps["step"] == traj[:, 0]).all()
    ring, T = M.RING, float(f"{traj[-1, 0] / 1e6:.1g}")     # 499500 steps -> 0.5

    def angle(x):
        return np.pi / 2 + 2 * np.pi * ((np.asarray(x) % ring) - ring / 2) / ring

    fig = plt.figure(figsize=(7.2, 3.7), dpi=110)
    fig.text(0.5, 0.955, f"Movie {lab}:  " + rf"$U_{{asym}}={ua:g}$, $\nu_h^*={nu:g}$", ha="center", va="center", fontsize=FS + 2)

    ax = fig.add_axes([0.01, 0.01, 0.50, 0.90])
    ax.set_xlim(-1.2, 1.2), ax.set_ylim(-1.2, 1.2), ax.set_aspect("equal"), ax.axis("off")
    a = angle(np.arange(ring))
    ax.scatter(np.cos(a), np.sin(a), s=22, c=TRACK, lw=0)
    mono = ax.scatter([], [], s=24, lw=0, zorder=2)
    minus = ax.scatter([], [], s=85, c=MINUS, edgecolors="white", linewidths=0.8, zorder=3)
    plus = ax.scatter([], [], s=85, c=PLUS, edgecolors="white", linewidths=0.8, zorder=3)
    clock = ax.text(0, 0.40, "", ha="center", va="center", fontsize=FS)
    size = ax.text(0, 0.24, "", ha="center", va="center", fontsize=FS)
    for i, (c, s, txt) in enumerate([(MINUS, 60, "down end"), (PLUS, 60, "up end"),
                                     (GTP, 24, "GTP bond"), (GDP, 24, "GDP bond")]):
        y = 0.04 - 0.16 * i
        ax.scatter([-0.26], [y], s=s, c=c, lw=0)
        ax.text(-0.15, y, txt, va="center", fontsize=FS - 1)

    kin = fig.add_axes([0.60, 0.145, 0.37, 0.745])
    M.kinogram(kin, traj)
    kin.set_ylim(0, T)
    M.style(kin, FS)
    kin.set_xticks([-50, 0, 50]), kin.set_yticks([0, T / 2, T])
    kin.set_yticklabels([f"{0:g}", f"{T / 2:g}", f"{T:g}"])
    kin.set_xlabel("filament position", fontsize=FS, labelpad=2)
    kin.set_ylabel(r"time ($10^6$ MC steps)", fontsize=FS, labelpad=3)
    band = kin.images[0]
    full = band.get_array().copy()
    now = kin.axhline(0, color="#d62728", lw=0.9, zorder=4)

    frames = []
    index = np.arange(0, len(snaps), STRIDE)
    for i in index:
        cells = snaps["pol"][i]
        k = np.nonzero(cells)[0]
        x = k + snaps["offset"][i]
        assert x[0] == traj[i, 1] and x[-1] == traj[i, 2]
        p = angle(x)
        xy = np.c_[np.cos(p), np.sin(p)]
        mono.set_offsets(xy)
        mono.set_color([GDP if c == 2 else GTP for c in cells[k]])
        minus.set_offsets(xy[:1]), plus.set_offsets(xy[-1:])
        t = traj[i, 0] / 1e6
        clock.set_text(rf"$t={t:.3f}\times10^6$ MC steps")
        size.set_text(f"{len(k)} monomers")
        shown = full.copy()
        shown[i + 1:] = 0                                # the kinogram up to this time
        band.set_data(shown)
        now.set_ydata([t, t])
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
    plt.close(fig)

    mid = frames[len(frames) // 2]
    os.makedirs(P.PREVIEW, exist_ok=True)
    mid.save(os.path.join(P.PREVIEW, f"Movie{lab}.png"))
    pal = mid.convert("P", palette=Image.ADAPTIVE, colors=48)
    gif = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
    path = os.path.join(OUT, f"Movie{lab}.gif")
    gif[0].save(path, save_all=True, append_images=gif[1:], loop=0,
                duration=[FRAME_MS] * (len(gif) - 1) + [HOLD_MS])
    mp4 = os.path.join(OUT, f"Movie{lab}.mp4")
    write_mp4(frames + [frames[-1]] * (HOLD_MS // FRAME_MS), mp4)
    return path, len(gif), os.path.getsize(path) / 1e6, os.path.getsize(mp4) / 1e6


def write_mp4(frames, path):
    """H.264 MP4 at the frame rate of the GIF, the last frame held as in the GIF; even size for yuv420p."""
    w, h = frames[0].size
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}",
           "-r", str(1000 // FRAME_MS), "-i", "-", "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2:color=white",
           "-c:v", "libopenh264", "-b:v", "2M", "-pix_fmt", "yuv420p", "-movflags", "+faststart", path]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as proc:
        for f in frames:
            proc.stdin.write(f.tobytes())
        proc.stdin.close()
        if proc.wait():
            raise SystemExit(f"ffmpeg failed on {path}")


def main():
    force = "--force" in sys.argv
    os.makedirs(OUT, exist_ok=True)
    jobs = [(lab, ua, nu, *simulate(ua, nu, force)) for lab, ua, nu in RUNS]
    with multiprocessing.Pool(3) as pool:
        for path, n, mb, mb4 in pool.imap(render, jobs):
            print(f"wrote {path} and .mp4: {n} frames, {mb:.1f} MB and {mb4:.1f} MB")


if __name__ == "__main__":
    main()
