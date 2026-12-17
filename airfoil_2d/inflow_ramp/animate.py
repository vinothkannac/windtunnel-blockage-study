#!/usr/bin/env python3
"""Animations of the inflow ramps from the snapshot runs of run_snapshots.sh (cases/anim_k*).

    animate.py           results/ramp_flow.{mp4,gif} and results/hold_vorticity.{mp4,gif}
    animate.py --test    one still of each, from whatever snapshots exist (layout check)

Both are pictures of the computed fields: vertex values are the mean of the adjacent cells and are
interpolated linearly inside each cell.  Nothing is interpolated in time.
"""
import math
import re
import subprocess
import sys
from pathlib import Path
import imageio.v2 as imageio
import imageio_ffmpeg
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
import plotstyle as ps                                   # noqa: E402
import matplotlib.pyplot as plt                          # noqa: E402
from airfoil_case import C, U, alpha_of, surface                 # noqa: E402
from filters import F_CUT, lowpass                       # noqa: E402
from postprocess import load, wind_axes                         # noqa: E402

OUT = HERE / "results"
TEST = "--test" in sys.argv
RATES = (("0.01", ps.BLUE), ("0.04", ps.ORANGE))
WINDOW = (-0.35, 2.15, -0.50, 0.75)                      # x0, x1, y0, y1 in chords, leading edge at 0
PX = (760, 380)
SPEED = LinearSegmentedColormap.from_list("speed", [(0, "#06142b"), (0.3, "#1f5fb0"), (0.625, "#dce9f8"), (0.8, "#f6d9b8"), (1, "#c8641e")])
VORT = LinearSegmentedColormap.from_list("vort", [(0, "#0d3f86"), (0.3, "#4a90e2"), (0.5, "#f4f4f4"),
                                                  (0.7, "#ee7b4b"), (1, "#8f2c0c")])
SPEED_NORM, VORT_NORM = Normalize(0, 1.6), Normalize(-25, 25)
x = 0.5 * (1 - np.cos(np.linspace(0, math.pi, 200)))
FOIL = np.array([surface(s, 1) for s in x] + [surface(s, -1) for s in x[::-1]]) / C


# ---------------------------------------------------------------- OpenFOAM binary files
def block(data, start, dtype, ncomp=1):
    """The binary list that starts after the next 'N\\n(' at or after start."""
    j = data.index(b"\n(", start)
    n = int(data[:j].split()[-1])
    a = np.frombuffer(data, dtype, n * ncomp, j + 2)
    return a.reshape(-1, ncomp) if ncomp > 1 else a, j + 2 + a.nbytes


class Mesh:
    """Cell quads of the z = 0 plane and a precomputed pixel interpolation for the plot window."""

    def __init__(self, case):
        d = case / "constant/polyMesh"
        raw = (d / "points").read_bytes()
        pts, _ = block(raw, raw.index(b"}"), "<f8", 3)
        raw = (d / "faces").read_bytes()
        offsets, end = block(raw, raw.index(b"}"), "<i4")
        verts, _ = block(raw, end, "<i4")
        raw = (d / "owner").read_bytes()
        owner, _ = block(raw, raw.index(b"\n}"), "<i4")
        front = np.flatnonzero(np.diff(offsets) == 4)
        quads = verts[offsets[front][:, None] + np.arange(4)]
        low = np.all(np.abs(pts[quads, 2]) < 1e-9, axis=1)
        self.quads, self.cells = quads[low], owner[front[low]]
        self.n = len(self.cells)
        self.count = np.bincount(self.quads.ravel(), minlength=len(pts))
        xy = pts[:, :2] / C
        raw = (d / "boundary").read_text()
        entry = raw[raw.index("airfoil"):]
        nf, start = (int(entry.split(k)[1].split(";")[0]) for k in ("nFaces", "startFace"))
        self.wall = np.unique(np.concatenate([verts[offsets[f]:offsets[f + 1]] for f in range(start, start + nf)]))
        self._weights(xy)

    def _weights(self, xy):
        x0, x1, y0, y1 = WINDOW
        w, h = PX
        pix = (xy - [x0, y0]) * [w / (x1 - x0), h / (y1 - y0)]
        self.ids = np.zeros((h, w, 3), int)
        self.wts = np.zeros((h, w, 3))
        for tri in np.concatenate([self.quads[:, [0, 1, 2]], self.quads[:, [0, 2, 3]]]):
            p0, p1, p2 = pix[tri]
            lo = np.maximum(np.floor(np.minimum(np.minimum(p0, p1), p2)).astype(int), 0)
            hi = np.minimum(np.ceil(np.maximum(np.maximum(p0, p1), p2)).astype(int) + 1, [w, h])
            det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])
            if np.any(hi <= lo) or abs(det) < 1e-12:
                continue
            X, Y = np.meshgrid(np.arange(lo[0], hi[0]) + 0.5, np.arange(lo[1], hi[1]) + 0.5)
            u = ((X - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (Y - p0[1])) / det
            v = ((p1[0] - p0[0]) * (Y - p0[1]) - (X - p0[0]) * (p1[1] - p0[1])) / det
            inside = (u >= -1e-6) & (v >= -1e-6) & (u + v <= 1 + 1e-6)
            self.ids[lo[1]:hi[1], lo[0]:hi[0]][inside] = tri
            self.wts[lo[1]:hi[1], lo[0]:hi[0]][inside] = np.stack([1 - u - v, u, v], axis=-1)[inside]

    def image(self, cell_values, no_slip=False):
        v = np.zeros(len(self.count))
        np.add.at(v, self.quads.ravel(), np.repeat(cell_values[self.cells], 4))
        v /= np.maximum(self.count, 1)
        if no_slip:
            v[self.wall] = 0
        return (v[self.ids] * self.wts).sum(axis=2)


def field(path, ncomp):
    raw = path.read_bytes()
    return block(raw, raw.index(b"internalField"), "<f8", ncomp)[0]


class Run:
    def __init__(self, k):
        self.case = HERE / f"cases/anim_k{k}"
        if TEST and not list(self.case.glob("0.0*/U")):
            self.case = HERE / "cases/ramp_k0.04"          # the only serial case with fields: stand-in for both
            k = "0.04"
        _, rate, t0, ta = map(float, (self.case / "ramp.txt").read_text().split())
        times = [d for d in self.case.iterdir() if re.fullmatch(r"[\d.]+(e-\d+)?", d.name) and float(d.name) > 0
                 and (d / "U").exists()]
        self.dirs = sorted(times, key=lambda d: float(d.name))
        self.t = np.array([float(d.name) for d in self.dirs])
        self.alpha = np.array([alpha_of(t, rate, t0, ta) for t in self.t])
        if TEST and not (self.case / "postProcessing").exists():
            d = np.loadtxt(OUT / f"ramp_k{k}.csv", delimiter=",", skiprows=1)
            self.ft, self.fa, self.cl, self.cd, self.cm = d.T
        else:
            self.ft, fy, fx, self.cm = load(self.case)
            self.fa = np.array([alpha_of(t, rate, t0, ta) for t in self.ft])
            self.cl, self.cd = wind_axes(fy, fx, self.fa)
        self.mesh = Mesh(self.case)

    def check(self, k):
        """The snapshot run must reproduce the published histories."""
        ref = np.loadtxt(OUT / f"ramp_k{k}.csv", delimiter=",", skiprows=1)
        t = ref[:, 0][ref[:, 0] <= self.ft[-1]]
        for j, name in ((2, "Cl"), (3, "Cd"), (4, "Cm")):
            diff = np.abs(np.interp(t, self.ft, {2: self.cl, 3: self.cd, 4: self.cm}[j]) - ref[: len(t), j]).max()
            print(f"k={k}: largest {name} difference from results/ramp_k{k}.csv = {diff:.2e}")


def flow_axes(fig, rect):
    ax = fig.add_axes(rect)
    ax.set_xlim(WINDOW[0], WINDOW[1])
    ax.set_ylim(WINDOW[2], WINDOW[3])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    im = ax.imshow(np.zeros(PX[::-1]), extent=WINDOW, origin="lower", interpolation="antialiased", aspect="auto")
    ax.add_patch(Polygon(FOIL, closed=True, fc="#2b2b2b", ec="#2b2b2b", lw=0.8, zorder=3))
    return ax, im


def colour_bar(fig, rect, cmap, norm, label):
    cax = fig.add_axes(rect)
    cb = fig.colorbar(ScalarMappable(norm, cmap), cax=cax, orientation="horizontal")
    cax.grid(False)
    cb.set_label(label, color=ps.INK2, fontsize=10)
    cb.outline.set_linewidth(0.4)


def frame_of(fig):
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()


def encode(frames, name, fps, gif_width):
    """MP4 at full size and a GIF with its own palette."""
    mp4, gif = OUT / f"{name}.mp4", OUT / f"{name}.gif"
    with imageio.get_writer(mp4, fps=fps, codec="libx264", quality=9, macro_block_size=2) as w:
        for f in frames:
            w.append_data(f)
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), "-v", "error", "-y", "-i", str(mp4), "-vf",
                    f"scale={gif_width}:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=160:stats_mode=full[p];"
                    "[b][p]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle", "-loop", "0", str(gif)], check=True)
    print(f"{gif.name}: {len(frames)} frames, {gif.stat().st_size / 1e6:.1f} MB")


# ---------------------------------------------------------------- 1. both ramps side by side, matched by angle
def ramp_animation(runs):
    steady = np.loadtxt(OUT / "steady_polar.csv", delimiter=",", skiprows=1)
    fig = plt.figure(figsize=(12, 8), dpi=110, facecolor="white")
    fig.text(0.025, 0.965, "Ramped inflow angle: a slow and a fast ramp", fontsize=19, fontweight="bold", va="top")
    fig.text(0.025, 0.917, "2D NACA 2412 · Re = 2.1e5 · k-ω SST URANS · flow speed around the section · "
             "both ramps shown at the same inflow angle, not the same time", fontsize=10.5, color=ps.INK2, va="top")
    angle = fig.text(0.975, 0.965, "", fontsize=19, fontweight="bold", ha="right", va="top")
    panels = []
    for i, ((k, col), run) in enumerate(zip(RATES, runs)):
        bottom = 0.505 - 0.375 * i
        _, im = flow_axes(fig, [0.025, bottom, 0.575, 0.345])
        fig.add_artist(plt.Line2D([0.025, 0.055], [bottom + 0.362] * 2, color=col, lw=4, transform=fig.transFigure))
        fig.text(0.062, bottom + 0.362, f"ramp k = {k}" + ("  (slow)" if i == 0 else "  (four times faster)"),
                 va="center", fontsize=11.5, fontweight="bold")
        panels.append(im)
    colour_bar(fig, [0.17, 0.085, 0.29, 0.016], SPEED, SPEED_NORM, "flow speed / freestream speed")
    arrow_ax = fig.add_axes([0.025, 0.02, 0.1, 0.1])
    arrow_ax.axis("off")
    arrow_ax.set_xlim(-0.2, 1.2)
    arrow_ax.set_ylim(-0.4, 0.8)
    arrow_ax.set_aspect("equal")
    arrow_ax.text(0, -0.3, "inflow", fontsize=10, color=ps.INK2)
    arrow = arrow_ax.annotate("", xy=(1, 0), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=ps.INK, lw=1.8))
    curves = []
    for rect, col_i, title, ylim, pick in (([0.67, 0.555, 0.305, 0.30], 1, "Lift coefficient", (0.2, 1.55), "cl"),
                                           ([0.67, 0.13, 0.305, 0.30], 2, "Drag coefficient", (0, 0.125), "cd")):
        ax = fig.add_axes(rect)
        ax.set(title=title, xlim=(-0.4, 16.4), ylim=ylim, xlabel="inflow angle [deg]", xticks=range(0, 17, 4))
        ax.plot(steady[:, 0], steady[:, col_i], "o--", color=ps.INK, ms=4, lw=1.1, label="quasi-steady")
        lines = []
        for (k, col), run in zip(RATES, runs):
            line, = ax.plot([], [], color=col, lw=2.4, label=f"k = {k}")
            dot, = ax.plot([], [], "o", color=col, ms=8, mec="white", mew=1.5)
            lines.append((line, dot, run, getattr(run, pick)))
        if col_i == 1:
            ax.legend(loc="upper left", fontsize=10)
        curves += lines
    angles = np.arange(0.2, 16.0001, 0.2) if not TEST else np.array([10.0])
    frames = []
    for n, a in enumerate(angles):
        for im, run in zip(panels, runs):
            d = run.dirs[int(np.argmin(np.abs(run.alpha - a)))]
            speed = np.linalg.norm(field(d / "U", 3), axis=1) / U
            im.set_data(SPEED(SPEED_NORM(run.mesh.image(speed, no_slip=True))))
        for line, dot, run, y in curves:
            m = (run.fa <= a) & (run.ft <= run.ft[np.argmax(run.fa >= min(a, 15.999))])
            line.set_data(run.fa[m][::5], y[m][::5])
            dot.set_data([a], [y[m][-1]])
        arrow.xy = (math.cos(math.radians(a)), math.sin(math.radians(a)))
        angle.set_text(f"inflow angle {a:4.1f}°")
        frames.append(frame_of(fig))
        if n % 20 == 0:
            print(f"ramp frame {n}/{len(angles)}", flush=True)
    plt.close(fig)
    if TEST:
        imageio.imwrite(OUT / "test_ramp.png", frames[0])
    else:
        encode(frames + [frames[-1]] * 18, "ramp_flow", 12, 1100)


# ---------------------------------------------------------------- 2. vortex shedding during the 16 deg hold
def moment(run):
    """Pitching moment of the snapshot run itself, so the trace and the fields are in step."""
    return run.ft, lowpass(run.cm, 1 / np.median(np.diff(run.ft)), F_CUT)


def shedding_window(run, periods=4):
    """A span of whole periods near the end of the hold, from the peaks of the moment coefficient."""
    t, y = moment(run)
    m = t > min(t[-1], run.ft[-1]) - 8 * C / U
    t, y = t[m], y[m]
    half = int(0.25 * C / U / np.median(np.diff(t)))      # peak = largest value within +- St^-1 / 2
    peaks = [i for i in range(half, len(y) - half) if y[i] == y[i - half:i + half + 1].max()]
    return t[peaks[-periods - 1]], t[peaks[-1]], periods


def hold_animation(run):
    if TEST:
        t1, t2, periods = run.t[-2] - 1e-9, run.t[-1] + 1e-9, 1
    else:
        t1, t2, periods = shedding_window(run)
    st = periods * C / U / (t2 - t1)
    frames_i = np.flatnonzero((run.t >= t1) & (run.t < t2))
    fig = plt.figure(figsize=(11, 8), dpi=110, facecolor="white")
    fig.text(0.03, 0.965, "Unsteady wake with the inflow held at 16°", fontsize=19, fontweight="bold", va="top")
    fig.text(0.03, 0.917, f"2D NACA 2412 · Re = 2.1e5 · k-ω SST URANS · vorticity · {periods} periods, St ≈ {st:.1f}, "
             "shown far slower than real time", fontsize=10.5, color=ps.INK2, va="top")
    _, im = flow_axes(fig, [0.03, 0.34, 0.94, 0.535])
    colour_bar(fig, [0.33, 0.305, 0.34, 0.016], VORT, VORT_NORM, "vorticity ω c / U   (blue: clockwise, red: anticlockwise)")
    ax = fig.add_axes([0.085, 0.085, 0.885, 0.13])
    ft, cm = moment(run)
    m = (ft >= t1) & (ft <= t2)
    tc = (ft[m] - t1) * U / C
    ax.plot(tc, cm[m], color=ps.ORANGE, lw=2.2)
    ax.set(xlim=(tc[0], tc[-1]), xlabel="time t U / c", ylabel="$C_M$")
    ax.set_title("Pitching moment about c/4 (4 kHz low-pass)", fontsize=11)
    cursor = ax.axvline(0, color=ps.INK, lw=1.4)
    frames = []
    for i in frames_i:
        d = run.dirs[i]
        vorticity = field(d / "vorticity", 3)[:, 2] if (d / "vorticity").exists() else np.zeros(run.mesh.n)
        im.set_data(VORT(VORT_NORM(run.mesh.image(vorticity * C / U))))
        cursor.set_xdata([(run.t[i] - t1) * U / C] * 2)
        frames.append(frame_of(fig))
    plt.close(fig)
    print(f"hold: St = {st:.2f} from {periods} periods, {len(frames)} frames")
    if TEST:
        imageio.imwrite(OUT / "test_hold.png", frames[-1])
    else:
        encode(frames, "hold_vorticity", 12, 1000)


if __name__ == "__main__":
    runs = [Run(k) for k, _ in RATES]
    if not TEST:
        for (k, _), run in zip(RATES, runs):
            run.check(k)
    ramp_animation(runs)
    hold_animation(runs[1])
