#!/usr/bin/env python3
"""Render the blockage-sweep video: the model grows smoothly inside the test section while the simulated
results build up in three plots underneath.

    python3 render_video.py [--frames N] [--test]

Top row    front, plan and side view of the test section.  The geometry is regenerated from params.py for
           every frame, so the picture is exact for every intermediate scale; the grey ghost is the nominal
           model (m = 1.0) for a fixed reference.
Plots      change of lift and drag against the free-air reference, and the wing flow state, all against the
           frontal-area blockage.  Markers exist only for designs I actually simulated and the lines only join
           those markers, so nothing between two simulated points is interpolated into a result.
Data       sweep/cases/*/metrics.json (written by extract.py).  Output: results/blockage_sweep.mp4

--test renders one low-resolution frame sequence to results/test.mp4 for layout checks.
"""
import glob
import importlib
import json
import math
import os
import sys

import imageio.v2 as imageio
import matplotlib
import numpy as np
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "geometry"))

N_FRAMES = int(sys.argv[sys.argv.index("--frames") + 1]) if "--frames" in sys.argv else 720
TEST = "--test" in sys.argv
M0, M1 = 0.70, 1.20                 # model-scale range covered by the sweep
FPS = 24

# shared palette and fonts (analysis/style.py)
sys.path.insert(0, os.path.join(HERE, "..", "analysis"))
import style  # noqa: E402
from style import INK, INK2, GRID, SURFACE, PART_COLOR  # noqa: E402
C_LIFT, C_DRAG, C_GAMMA, C_SEP = style.BLUE, style.ORANGE, style.AQUA, style.VIOLET
style.apply()

with open(os.path.join(HERE, "..", "results", "blockage_m1.json")) as fh:
    B1 = json.load(fh)["blockage_pct"]          # frontal-area blockage of the nominal model [%]


def build(m):
    """Model triangles (tunnel frame, pitched) at scale m, as arrays of shape (n, 3, 3), and the params module."""
    os.environ["WT_M"] = f"{m:.5f}"
    os.environ["WT_FREEAIR"] = "0"
    import params
    import make_geometry as mg
    importlib.reload(params)
    importlib.reload(mg)
    parts = {"fuselage": mg.fuselage(), "wing": mg.wing(), "htail": mg.htail(), "vtail": mg.vtail()}
    solids = {k: mg.outward([tuple(mg.pitch(p) for p in t) for t in v]) for k, v in parts.items()}
    solids["sting"] = mg.outward(mg.sting())
    return params, {k: np.array(v).reshape(-1, 3, 3) for k, v in solids.items()}


# ---------------------------------------------------------------- simulated data
def load_results():
    """One row per simulated design: blockage and the metrics relative to the free-air reference."""
    runs = {}
    for f in glob.glob(os.path.join(HERE, "cases", "*", "metrics.json")):
        d = json.load(open(f))
        runs[d["name"]] = d
    free = runs.get("free")
    rows = []
    if not free:
        return rows
    for name, d in sorted(runs.items(), key=lambda kv: kv[1]["m"]):
        if name == "free":
            continue
        rows.append({"m": d["m"], "blockage": B1 * d["m"] ** 2,
                     "dCL": 100 * (d["CL"] / free["CL"] - 1), "dCD": 100 * (d["CD"] / free["CD"] - 1),
                     "gamma": d.get("gamma_up_mean"), "sep": d.get("sep_frac")})
    return rows


DATA = load_results()
X_RANGE = (B1 * M0 ** 2 - 0.15, B1 * M1 ** 2 + 0.15)


def padded(key, lo_fix=None, hi_fix=None):
    vals = [r[key] for r in DATA if r.get(key) is not None] + [0.0]
    lo, hi = min(vals), max(vals)
    pad = 0.18 * (hi - lo or 1.0)
    return (lo_fix if lo_fix is not None else lo - pad, hi_fix if hi_fix is not None else hi + pad)


# ---------------------------------------------------------------- figure layout (1920 x 1080)
DPI = 60 if TEST else 120
fig = plt.figure(figsize=(16, 9), dpi=DPI, facecolor=SURFACE)
axF = fig.add_axes([0.02, 0.385, 0.22, 0.42])
axT = fig.add_axes([0.262, 0.385, 0.355, 0.42])
axS = fig.add_axes([0.628, 0.385, 0.355, 0.42])
axInfo = fig.add_axes([0.0, 0.0, 1.0, 1.0]); axInfo.axis("off"); axInfo.set_zorder(-1)
axL = fig.add_axes([0.065, 0.095, 0.265, 0.205])
axD = fig.add_axes([0.395, 0.095, 0.265, 0.205])
axG = fig.add_axes([0.725, 0.095, 0.265, 0.205])


def static_text():
    fig.text(0.02, 0.965, "Blockage in a closed test section: effect on lift, drag and wing flow state",
             fontsize=21, fontweight="bold", ha="left", va="top")
    fig.text(0.02, 0.918, "RANS CFD of a sting-mounted swept-wing transport model at constant chord Reynolds number "
             "Re_c = 2.1e5 (OpenFOAM, k-ω SST with Langtry-Menter transition)", fontsize=11.5, color=INK2, ha="left", va="top")
    fig.add_artist(Line2D([0.02, 0.98], [0.885, 0.885], color=GRID, lw=1.2, transform=fig.transFigure))
    fig.add_artist(Line2D([0.02, 0.98], [0.355, 0.355], color=GRID, lw=1.0, transform=fig.transFigure))
    fig.text(0.02, 0.028, "Markers are simulated designs; lines only join simulated points.  Half-model coefficients; tunnel values use the "
             "measured empty-tunnel dynamic pressure at the model, free air its own.  Free-air turbulence at the model matched to the empty tunnel (Tu 0.3 %).",
             fontsize=8.5, color=INK2, ha="left", va="center")


ORDER = {"F": ["sting", "htail", "vtail", "wing", "fuselage"], "T": ["fuselage", "sting", "wing", "htail", "vtail"],
         "S": ["fuselage", "wing", "htail", "sting", "vtail"]}
IDX = {"F": (1, 2), "T": (0, 1), "S": (0, 2)}


def draw_model(ax, sol, view, ghost=False, xmax=None):
    i, j = IDX[view]
    for k in ORDER[view]:
        t = sol[k]
        if xmax is not None:
            t = t[t[:, :, 0].max(axis=1) < xmax]
        for mirror in ((1, -1) if view != "S" else (1,)):
            c = t[:, :, [i, j]].copy()
            if mirror == -1:
                c[:, :, 0 if view == "F" else 1] *= -1
            colour = "#bdbdbd" if ghost else PART_COLOR[k]
            ax.add_collection(PolyCollection(c, facecolors=colour, edgecolors=colour, linewidths=0.25,
                                             alpha=0.55 if ghost else 1.0, zorder=2 if ghost else 3))


def draw_walls(ax, view, W, H, x0, x1):
    band = "#d9d9d9"
    if view == "F":
        ax.add_patch(Rectangle((-0.285, -0.235), 0.57, 0.47, fc=band, ec="none", zorder=0))
        ax.add_patch(Rectangle((-W / 2, -H / 2), W, H, fc="white", ec=INK, lw=2.4, zorder=1))
    else:
        half = W / 2 if view == "T" else H / 2
        for sgn in (1, -1):
            ax.add_patch(Rectangle((x0, sgn * half if sgn > 0 else -half - 0.1), x1 - x0, 0.1, fc=band, ec="none", zorder=0))
            ax.plot([x0, x1], [sgn * half] * 2, color=INK, lw=2.4, zorder=1)


P1, SOL1 = build(1.0)                                # nominal model, used as the ghost
writer = imageio.get_writer(os.path.join(HERE, "..", "results", "test.mp4" if TEST else "blockage_sweep.mp4"),
                            fps=FPS, codec="libx264", quality=8, macro_block_size=1)
ease = M0 + (M1 - M0) * (0.5 - 0.5 * np.cos(np.pi * np.linspace(0, 1, N_FRAMES)))     # slow at both ends

YL, YD = padded("dCL"), padded("dCD")
for fi, m in enumerate(ease):
    P, sol = build(m)
    W, H = P.W_TS, P.H_TS
    x0, x1 = P.PIVOT_X - 0.47, P.PIVOT_X + 0.50
    tip = sol["wing"][:, :, 1].max()
    blockage = B1 * m * m

    # ---- three views
    for ax, view, title in ((axF, "F", "FRONT  (looking downstream)"), (axT, "T", "PLAN"), (axS, "S", "SIDE")):
        ax.cla(); ax.set_aspect("equal", anchor="N"); ax.axis("off")
        draw_walls(ax, view, W, H, x0, x1)
        draw_model(ax, SOL1, view, ghost=True, xmax=x1)
        draw_model(ax, sol, view, xmax=x1)
        ax.set_title(title, fontsize=10.5, fontweight="bold", loc="left", pad=4)
    axF.set_xlim(-0.285, 0.285); axF.set_ylim(-0.235, 0.235)
    axT.set_xlim(x0, x1); axT.set_ylim(-0.29, 0.29)
    axS.set_xlim(x0, x1); axS.set_ylim(-0.29, 0.29)
    axF.annotate("", xy=(tip, 0.05), xytext=(W / 2, 0.05), arrowprops=dict(arrowstyle="<->", color="#b00000", lw=1.1))
    axF.text(W / 2 - 0.005, 0.075, f"gap {1000 * (W / 2 - tip):.0f} mm", color="#b00000", fontsize=9, ha="right")
    axF.text(0, -0.262, "grey = nominal model (m = 1.0)", fontsize=8.5, color=INK2, ha="center")

    # ---- information strip
    axInfo.cla(); axInfo.axis("off"); axInfo.set_xlim(0, 1); axInfo.set_ylim(0, 1)
    axInfo.text(0.02, 0.845, f"model scale  m = {m:.2f}", fontsize=13, fontweight="bold", va="center")
    axInfo.text(0.25, 0.845, f"blockage  {blockage:.2f} %", fontsize=13, fontweight="bold", va="center", color=INK)
    axInfo.text(0.43, 0.845, f"span / tunnel width  {2 * P.WING_SEMI / W:.2f}", fontsize=11.5, va="center", color=INK2)
    axInfo.text(0.66, 0.845, f"tunnel speed  {P.U_TS:.1f} m/s", fontsize=11.5, va="center", color=INK2)
    axInfo.text(0.84, 0.845, f"Re_c = {P.RE_C:.2e}", fontsize=11.5, va="center", color=INK2)

    # ---- result panels
    shown = [r for r in DATA if r["m"] <= m + 2e-3]
    panels = ((axL, "dCL", C_LIFT, "Lift coefficient CL", "change vs free air  [%]", YL, "{:+.1f} %"),
              (axD, "dCD", C_DRAG, "Drag coefficient CD", "change vs free air  [%]", YD, "{:+.1f} %"))
    for ax, key, col, title, ylab, ylim, fmt in panels:
        ax.cla(); ax.set_xlim(*X_RANGE); ax.set_ylim(*ylim)
        ax.axhline(0, color=INK, lw=0.9); ax.text(X_RANGE[1], 0, " free air", fontsize=8.5, color=INK2, va="bottom", ha="right")
        pts = [(r["blockage"], r[key]) for r in shown]
        if pts:
            ax.plot(*zip(*pts), "-", color=col, lw=2.2)
            ax.plot(*zip(*pts), "o", color=col, ms=9, mec="white", mew=1.6)
            left = len(pts) == 1                        # first point sits by the y axis: label to its right
            ax.annotate(fmt.format(pts[-1][1]), pts[-1], xytext=(9 if left else -9, 9 if key == "dCL" else -17), textcoords="offset points",
                        ha="left" if left else "right", fontsize=10.5, zorder=5,
                        fontweight="bold", color=INK, bbox=dict(fc=SURFACE, ec="none", pad=1.0))
        ax.axvline(blockage, color=INK2, lw=1, ls="--")
        ax.set_title(title, fontsize=11.5, fontweight="bold", loc="left"); ax.set_ylabel(ylab, fontsize=9.5, color=INK2)
        ax.set_xlabel("frontal-area blockage  [%]", fontsize=9.5, color=INK2)
        ax.grid(color=GRID, lw=0.8); ax.tick_params(colors=INK2, labelsize=9)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    ax = axG
    ax.cla(); ax.set_xlim(*X_RANGE); ax.set_ylim(0, 1)
    for key, col, lab in (("gamma", C_GAMMA, "mean intermittency γ  (0 laminar, 1 turbulent)"), ("sep", C_SEP, "separated area fraction")):
        pts = [(r["blockage"], r[key]) for r in shown if r.get(key) is not None]
        if pts:
            ax.plot(*zip(*pts), "-", color=col, lw=2.2); ax.plot(*zip(*pts), "o", color=col, ms=9, mec="white", mew=1.6)
        ty = 0.62 if key == "gamma" else 0.36          # fixed label rows with a coloured key line (text stays in ink)
        ax.plot([X_RANGE[0] + 0.05, X_RANGE[0] + 0.22], [ty, ty], "-", color=col, lw=2.2)
        ax.text(X_RANGE[0] + 0.27, ty, lab, color=INK, fontsize=9, va="center", ha="left")
    ax.axvline(blockage, color=INK2, lw=1, ls="--")
    ax.set_title("Wing flow state (upper surface)", fontsize=11.5, fontweight="bold", loc="left")
    ax.set_ylabel("fraction  [–]", fontsize=9.5, color=INK2); ax.set_xlabel("frontal-area blockage  [%]", fontsize=9.5, color=INK2)
    ax.grid(color=GRID, lw=0.8); ax.tick_params(colors=INK2, labelsize=9)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    if fi == 0:
        static_text()
    fig.canvas.draw()
    writer.append_data(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
    if fi % 60 == 0:
        print(f"frame {fi} / {N_FRAMES}", flush=True)
    if TEST and fi >= N_FRAMES - 1:
        break
writer.close()
print("done")
