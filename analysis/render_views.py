#!/usr/bin/env python3
"""Render the model and tunnel geometry as presentation-quality figures -> docs/images/.

    python3 render_views.py            (needs numpy and matplotlib; see requirements.txt)

All figures read the STL files and params.py, so they always show the geometry that was actually meshed.
Design rules I follow for every figure: one header (title + subtitle), one legend that names every colour,
dimensions in millimetres on the drawings, and a footer stating the reference frame and the flow direction.
Part colours are fixed (wing blue, horizontal tail orange, vertical tail violet) so a colour means the same
thing in every figure and in the video.
"""
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "geometry"))
from params import *            # noqa: E402,F401
import make_geometry as mg      # noqa: E402

OUT = os.path.join(HERE, "..", "docs", "images")
STL = os.path.join(HERE, "..", "geometry", "stl")
os.makedirs(OUT, exist_ok=True)
if not os.path.exists(os.path.join(STL, "model.stl")):
    subprocess.run([sys.executable, os.path.join(HERE, "..", "geometry", "make_geometry.py")], check=True, stdout=subprocess.DEVNULL)

# ---------------------------------------------------------------- style
sys.path.insert(0, HERE)
import style                    # noqa: E402
from style import BLUE, INK, INK2, GRID, SURFACE, PART_COLOR, PART_LABEL, header, footer   # noqa: E402
TUNNEL_TEST = (0.145, 0.490, 0.878, 0.16)       # test-section walls
TUNNEL_REST = (0.55, 0.62, 0.70, 0.07)          # all other walls
style.apply()


def read_stl(path):
    parts, cur = {}, None
    for line in open(path):
        w = line.split()
        if w and w[0] == "solid":
            cur = parts.setdefault(w[1], [])
        elif w and w[0] == "vertex":
            cur.append([float(v) for v in w[1:4]])
    return {k: np.array(v).reshape(-1, 3, 3) for k, v in parts.items()}


MODEL, TUNNEL = read_stl(os.path.join(STL, "model.stl")), read_stl(os.path.join(STL, "tunnel.stl"))
PARTS = ["fuselage", "wing", "htail", "vtail", "sting"]


def shade(tris, base, light=(0.4, -0.5, 0.8)):
    """Flat Lambert shading with a floor of 45 % so that no facet goes black."""
    n = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-30
    lv = np.array(light) / np.linalg.norm(light)
    f = 0.45 + 0.55 * np.abs(n @ lv)
    return np.clip(f[:, None] * np.array(matplotlib.colors.to_rgb(base)), 0, 1)


def part_legend(fig, parts=PARTS, y=0.065):
    """One horizontal legend row above the footer so it can never collide with the drawings."""
    handles = [Patch(facecolor=PART_COLOR[p], edgecolor="none", label=PART_LABEL[p]) for p in parts]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, y), frameon=False, fontsize=10, ncol=len(parts),
               handlelength=1.2, columnspacing=2.2, labelcolor=INK)


def new_figure(w=16, h=9):
    fig = plt.figure(figsize=(w, h), facecolor=SURFACE)
    return fig


def project(pts, el, az):
    """Orthographic projection: screen x, screen y and depth (larger = nearer), angles as in matplotlib 3D."""
    e, a = np.radians(el), np.radians(az)
    d = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    r = np.array([-np.sin(a), np.cos(a), 0.0])
    return pts @ r, pts @ np.cross(d, r), pts @ d


def draw_model(ax, parts, el, az, xmax=None):
    """All parts in one depth-sorted collection (painter's algorithm), so that nothing shows through."""
    tris, cols = [], []
    for k in parts:
        t = MODEL[k]
        if k == "sting" and xmax is not None:            # keep only the part near the model
            t = t[t[:, :, 0].max(axis=1) < xmax]
        tris.append(t); cols.append(shade(t, PART_COLOR[k]))
    tris, cols = np.concatenate(tris), np.concatenate(cols)
    img, extent = rasterise(np.stack(project(tris, el, az), axis=2), cols)
    ax.imshow(img, extent=extent, interpolation="antialiased", zorder=3)
    ax.set_autoscale_on(True)                            # imshow switches it off; the walls must stay in view


def rasterise(t, cols, size=2600, ss=2):
    """Depth-buffered image of triangles t (n, 3, [x, y, depth]), supersampled ss times for smooth edges."""
    lo, hi = t[..., :2].min((0, 1)), t[..., :2].max((0, 1))
    scale = size * ss / (hi - lo).max()
    w, h = (np.ceil((hi - lo) * scale / ss).astype(int) + 1) * ss
    xy = (t[..., :2] - lo) * scale
    zbuf = np.full((h, w), -np.inf)
    img = np.zeros((h, w, 4))
    for (p0, p1, p2), z, c in zip(xy, t[..., 2], cols):
        det = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1])
        if abs(det) < 1e-9:
            continue
        x0, y0 = np.floor(np.minimum(np.minimum(p0, p1), p2)).astype(int)
        x1, y1 = np.ceil(np.maximum(np.maximum(p0, p1), p2)).astype(int) + 1
        X, Y = np.meshgrid(np.arange(x0, min(x1, w)) + 0.5, np.arange(y0, min(y1, h)) + 0.5)
        u = ((X - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (Y - p0[1])) / det
        v = ((p1[0] - p0[0]) * (Y - p0[1]) - (X - p0[0]) * (p1[1] - p0[1])) / det
        inside = (u >= -1e-6) & (v >= -1e-6) & (u + v <= 1 + 1e-6)
        if not inside.any():
            continue
        depth = z[0] + u * (z[1] - z[0]) + v * (z[2] - z[0])
        zz = zbuf[y0:y0 + X.shape[0], x0:x0 + X.shape[1]]
        win = inside & (depth > zz)
        zz[win] = depth[win]
        img[y0:y0 + X.shape[0], x0:x0 + X.shape[1]][win] = (*c, 1.0)
    img = img.reshape(h // ss, ss, w // ss, ss, 4).mean((1, 3))        # premultiplied average
    a = img[..., 3:]
    img[..., :3] = np.divide(img[..., :3], a, out=np.ones_like(img[..., :3]), where=a > 0)
    return np.clip(img[::-1], 0, 1), (lo[0], lo[0] + w / scale, lo[1], lo[1] + h / scale)


def draw_tunnel(ax, el, az, lw=1.0):
    """Tunnel walls as translucent panels with clean outlines: the four corner lines and the section frames."""
    st = mg.tunnel_stations()
    ring = np.array([[(x, -w / 2, -h / 2), (x, w / 2, -h / 2), (x, w / 2, h / 2), (x, -w / 2, h / 2)] for x, w, h in st])
    quads, fill = [], []
    for i in range(len(st) - 1):
        test = X_TS0 - 1e-6 <= st[i][0] and st[i + 1][0] <= X_TS1 + 1e-6
        for j in range(4):
            quads.append([ring[i, j], ring[i, (j + 1) % 4], ring[i + 1, (j + 1) % 4], ring[i + 1, j]])
            fill.append((0.145, 0.490, 0.878, 0.11) if test else (0.55, 0.62, 0.70, 0.08))
    x, y, _ = project(np.array(quads), el, az)
    ax.add_collection(PolyCollection(np.stack([x, y], axis=2), facecolors=fill, edgecolors="none", zorder=1))
    for j in range(4):                                   # corner lines
        x, y, _ = project(ring[:, j], el, az)
        ax.plot(x, y, color="#5d6d7e", lw=lw, zorder=2)
    for xs_ in (0, X_CON0, X_TS0, X_TS1, X_DIF1, X_OUT):  # section frames
        i = int(np.argmin([abs(s_[0] - xs_) for s_ in st]))
        x, y, _ = project(ring[i][[0, 1, 2, 3, 0]], el, az)
        test = xs_ in (X_TS0, X_TS1)
        ax.plot(x, y, color=BLUE if test else "#5d6d7e", lw=1.6 * lw if test else 0.8 * lw, zorder=2)


def panel(fig, rect):
    ax = fig.add_axes(rect); ax.set_aspect("equal"); ax.axis("off"); ax.margins(0.02)
    return ax


def dim_line(ax, p0, p1, text, offset=(0, 0), fs=9, color=INK2, rot=0, ha="center", va="bottom"):
    """Dimension arrow between p0 and p1 with the label at its midpoint."""
    ax.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="<->", color=color, lw=0.9, shrinkA=0, shrinkB=0))
    ax.text((p0[0] + p1[0]) / 2 + offset[0], (p0[1] + p1[1]) / 2 + offset[1], text, fontsize=fs, color=color,
            ha=ha, va=va, rotation=rot)


# ---------------------------------------------------------------- 1. hero view of the model
X0 = PIVOT_X - PIVOT_BODY_X
MX, MY, MZ = (X0 - 0.02, X0 + FUS_L + 0.10), (-0.2, 0.2), (-0.12, 0.12)

fig = new_figure()
header(fig, "Generic swept-wing transport model on sting",
       f"Sting-mounted at α = {ALPHA:.0f}° in the test section · fuselage {FUS_L*1000:.0f} mm · wing span {2*WING_SEMI*1000:.0f} mm "
       f"· mean chord {CBAR*1000:.1f} mm · Re_c = {RE_C:.2g} at {U_TS:.0f} m/s")
ax = panel(fig, [0.03, 0.16, 0.94, 0.70])
draw_model(ax, PARTS, 22, -38, xmax=MX[1]); ax.autoscale_view()
part_legend(fig)
fig.text(0.50, 0.125, "Flow direction: +x (towards the sting)", ha="center", fontsize=10, color=INK2)
footer(fig, "Geometry generated by geometry/make_geometry.py from geometry/params.py · nominal model scale m = 1.0 · "
            "view: isometric, front-left")
fig.savefig(f"{OUT}/01_model_isometric.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 2. three-view engineering drawing (body frame, alpha = 0)
body = {"fuselage": np.array(mg.fuselage()).reshape(-1, 3, 3), "wing": np.array(mg.wing()).reshape(-1, 3, 3),
        "htail": np.array(mg.htail()).reshape(-1, 3, 3), "vtail": np.array(mg.vtail()).reshape(-1, 3, 3)}
ORDER = {"top": ["fuselage", "wing", "htail", "vtail"], "side": ["fuselage", "wing", "htail", "vtail"],
         "front": ["htail", "vtail", "wing", "fuselage"]}
IDX = {"top": (0, 1), "side": (0, 2), "front": (1, 2)}


def silhouette(ax, view):
    i, j = IDX[view]
    for k in ORDER[view]:
        t = body[k][:, :, [i, j]]
        ax.add_collection(PolyCollection(t, facecolors=PART_COLOR[k], edgecolors=PART_COLOR[k], linewidths=0.3))


span, length = 2 * WING_SEMI, FUS_L
zmax = max(body[k][:, :, 2].max() for k in body)
zmin = min(body[k][:, :, 2].min() for k in body)
fig = new_figure()
header(fig, "Model three-view drawing",
       "Body frame, α = 0°, millimetres · the horizontal tail is mounted slightly above the wing plane")
axT = fig.add_axes([0.04, 0.50, 0.58, 0.36]); axS = fig.add_axes([0.04, 0.10, 0.58, 0.32]); axF = fig.add_axes([0.66, 0.30, 0.30, 0.42])
for ax in (axT, axS, axF):
    ax.set_aspect("equal"); ax.axis("off")
silhouette(axT, "top"); silhouette(axS, "side"); silhouette(axF, "front")
axT.set_xlim(-0.04, length + 0.04); axT.set_ylim(-WING_SEMI - 0.045, WING_SEMI + 0.045)
axS.set_xlim(-0.04, length + 0.04); axS.set_ylim(zmin - 0.04, zmax + 0.03)
axF.set_xlim(-WING_SEMI - 0.04, WING_SEMI + 0.04); axF.set_ylim(zmin - 0.04, zmax + 0.03)
axT.text(-0.04, WING_SEMI + 0.045, "TOP VIEW", fontsize=10, fontweight="bold", va="top")
axS.text(-0.04, zmax + 0.03, "SIDE VIEW", fontsize=10, fontweight="bold", va="top")
axF.text(-WING_SEMI - 0.04, zmax + 0.03, "FRONT VIEW", fontsize=10, fontweight="bold", va="top")
dim_line(axT, (0, -WING_SEMI - 0.025), (length, -WING_SEMI - 0.025), f"length {length*1000:.0f}", offset=(0, -0.006), va="top")
dim_line(axT, (length + 0.02, -WING_SEMI), (length + 0.02, WING_SEMI), f"span {span*1000:.0f}", offset=(0.012, 0), rot=90, va="center", ha="left")
dim_line(axF, (-WING_SEMI, zmin - 0.022), (WING_SEMI, zmin - 0.022), f"span {span*1000:.0f}", offset=(0, 0.004))
dim_line(axS, (-0.02, zmin), (-0.02, zmax), f"overall height {(zmax-zmin)*1000:.0f}", offset=(-0.004, 0), rot=90, va="center", ha="right")
axS.plot([PIVOT_BODY_X], [0], marker="+", color=INK, ms=11, mew=1.3)
axS.annotate("pitch / moment reference", (PIVOT_BODY_X, 0), (PIVOT_BODY_X + 0.03, zmin - 0.018), fontsize=8.5, color=INK2,
             arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
part_legend(fig, parts=["fuselage", "wing", "htail", "vtail"])
fig.text(0.66, 0.24, f"NACA 2412 wing · sweep {WING_SWEEP_LE:.0f}° · dihedral {WING_DIHEDRAL:.0f}° · tip twist {WING_TWIST_TIP:.0f}°\n"
         f"root / tip chord {WING_C_ROOT*1000:.0f} / {WING_C_TIP*1000:.0f} mm · taper {WING_C_TIP/WING_C_ROOT:.2f}\n"
         f"reference area (full wing) {S_REF*1e4:.0f} cm² · mean chord {CBAR*1000:.1f} mm", fontsize=9, color=INK2, va="top")
footer(fig, "The sting (not shown) leaves the fuselage base and stays aligned with the tunnel axis while the model pitches on it.")
fig.savefig(f"{OUT}/02_model_three_view.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 3. model from six directions
views = [("Front-left isometric", 22, -35), ("Rear-right isometric", 22, 145), ("Side", 0, -90),
         ("Top", 90, -90), ("Front", 0, 180), ("Underside", -60, -40)]
fig = new_figure(16, 10)
header(fig, "Model seen from six directions", f"Tunnel frame, pitched {ALPHA:.0f}° nose-up · flow along +x")
for n, (name, el, az) in enumerate(views):
    ax = panel(fig, [0.03 + (n % 3) * 0.32, 0.50 - (n // 3) * 0.37, 0.30, 0.32])
    draw_model(ax, PARTS, el, az, xmax=MX[1]); ax.autoscale_view()
    fig.text(0.03 + (n % 3) * 0.32 + 0.155, 0.845 - (n // 3) * 0.37, name, ha="center", fontsize=11, fontweight="bold")
part_legend(fig)
footer(fig, "Orthographic renderings of model.stl · colours as in the other figures")
fig.savefig(f"{OUT}/03_model_six_views.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 4. tunnel layout drawing (side and plan)
st = mg.tunnel_stations()
xs = np.array([s[0] for s in st]); ws = np.array([s[1] for s in st]); hs = np.array([s[2] for s in st])
sections = [("Settling chamber", 0, X_CON0), ("Contraction (6 : 1)", X_CON0, X_TS0), ("Test section", X_TS0, X_TS1),
            ("Diffuser", X_TS1, X_DIF1), ("Exit extension", X_DIF1, X_OUT)]
fig = new_figure()
header(fig, "Wind tunnel layout: open circuit with a closed test section",
       f"Contraction ratio {CR:.0f} · test section {W_TS*1000:.0f} × {H_TS*1000:.0f} mm × {L_TS*1000:.0f} mm · "
       f"{U_TS:.0f} m/s · wall divergence {DELTA_WALL*1000:.0f} mm per wall")
axs = fig.add_axes([0.05, 0.50, 0.90, 0.34]); axp = fig.add_axes([0.05, 0.14, 0.90, 0.34])
for ax, dim, lab in ((axs, hs, "SIDE VIEW (x–z), flow left to right"), (axp, ws, "PLAN VIEW (x–y)")):
    ax.fill_between(xs, -dim / 2, dim / 2, color="#eef3f8", zorder=0)
    ax.plot(xs, dim / 2, color=INK, lw=1.8); ax.plot(xs, -dim / 2, color=INK, lw=1.8)
    ax.plot([0, 0], [-dim[0] / 2, dim[0] / 2], color=INK, lw=1.8); ax.plot([xs[-1]] * 2, [-dim[-1] / 2, dim[-1] / 2], color=INK, lw=1.8)
    ax.fill_between([X_TS0, X_TS1], -dim[xs >= X_TS0][0] / 2, dim[xs >= X_TS0][0] / 2, color="#257de0", alpha=0.10, lw=0)
    for nm, a, b in sections:
        ax.plot([a, a], [-dim.max() / 2, dim.max() / 2 + 0.05], color=GRID, lw=1, ls="--", zorder=0)
        ax.text((a + b) / 2, dim.max() / 2 + 0.07, nm, ha="center", fontsize=9.5, color=INK, fontweight="bold" if nm == "Test section" else None)
    ax.set_aspect("equal"); ax.set_xlim(-0.1, X_OUT + 0.1); ax.set_ylim(-dim.max() / 2 - 0.1, dim.max() / 2 + 0.34); ax.axis("off")
    ax.text(-0.1, dim.max() / 2 + 0.33, lab, fontsize=10, fontweight="bold", va="top")
for k in PARTS:                                         # the model in its test-section position
    t = MODEL[k]
    if k == "sting":
        t = t[t[:, :, 0].max(axis=1) < X_OUT]
    axs.add_collection(PolyCollection(t[:, :, [0, 2]], facecolors=PART_COLOR[k], edgecolors=PART_COLOR[k], linewidths=0.2, zorder=3))
    axp.add_collection(PolyCollection(t[:, :, [0, 1]], facecolors=PART_COLOR[k], edgecolors=PART_COLOR[k], linewidths=0.2, zorder=3))
    m = t.copy(); m[:, :, 1] *= -1
    axp.add_collection(PolyCollection(m[:, :, [0, 1]], facecolors=PART_COLOR[k], edgecolors=PART_COLOR[k], linewidths=0.2, zorder=3))
dim_line(axs, (0, -H_SET / 2 - 0.04), (X_OUT, -H_SET / 2 - 0.04), f"overall length {X_OUT:.2f} m", offset=(0, -0.02), va="top")
dim_line(axs, (-0.04, -H_SET / 2), (-0.04, H_SET / 2), f"{H_SET*1000:.0f}", offset=(-0.02, 0), rot=90, va="center", ha="right")
dim_line(axp, (-0.04, -W_SET / 2), (-0.04, W_SET / 2), f"{W_SET*1000:.0f}", offset=(-0.02, 0), rot=90, va="center", ha="right")
dim_line(axs, (X_OUT + 0.04, -H_EX / 2), (X_OUT + 0.04, H_EX / 2), f"{H_EX*1000:.0f}", offset=(0.03, 0), rot=90, va="center", ha="left")
dim_line(axp, (X_OUT + 0.04, -W_EX / 2), (X_OUT + 0.04, W_EX / 2), f"{W_EX*1000:.0f}", offset=(0.03, 0), rot=90, va="center", ha="left")
dim_line(axs, (X_TS0 - 0.0, H_TS / 2 + 0.03), (X_TS1, H_TS / 2 + 0.03), f"{L_TS*1000:.0f}", offset=(0, 0.005))
dim_line(axs, (X_TS0 + 0.05, -H_TS / 2), (X_TS0 + 0.05, H_TS / 2), f"{H_TS*1000:.0f}", offset=(0.012, 0), rot=90, va="center", ha="left")
part_legend(fig)
footer(fig, "Dimensions in millimetres · diffuser area ratio 1.9 · the model is drawn at its test-section position (pivot x = "
            f"{PIVOT_X:.2f} m) · the plan view shows the full model, the CFD uses the half model on the symmetry plane")
fig.savefig(f"{OUT}/04_tunnel_layout.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 5. tunnel in 3D
fig = new_figure()
header(fig, "Wind tunnel with model installed", "Transparent walls; the test section is shaded blue · flow from the settling chamber (left) to the exit (right)")
ax = panel(fig, [0.03, 0.14, 0.94, 0.72])
draw_tunnel(ax, 20, -55, lw=1.2); draw_model(ax, PARTS, 20, -55); ax.autoscale_view()
handles = [Patch(facecolor=TUNNEL_TEST, edgecolor="none", label="Test section"), Patch(facecolor=TUNNEL_REST, edgecolor="none", label="Settling chamber, contraction, diffuser")]
fig.legend(handles=handles + [Patch(facecolor=PART_COLOR[p], edgecolor="none", label=PART_LABEL[p]) for p in ("wing", "htail", "vtail", "sting")],
           loc="lower center", bbox_to_anchor=(0.5, 0.065), frameon=False, fontsize=9.5, ncol=6, columnspacing=1.6)
footer(fig, f"Overall length {X_OUT:.1f} m · settling chamber {W_SET*1000:.0f} × {H_SET*1000:.0f} mm · test section {W_TS*1000:.0f} × {H_TS*1000:.0f} mm · isometric view")
fig.savefig(f"{OUT}/05_tunnel_isometric.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 6. tunnel from four directions
tv = [("Isometric, from the inlet side", 22, -50), ("Isometric, from the exit side", 25, 40), ("Side", 0, -90), ("Plan", 90, -90)]
fig = new_figure(16, 10)
header(fig, "Wind tunnel seen from four directions", "Model installed at its test-section position")
for n, (name, el, az) in enumerate(tv):
    ax = panel(fig, [0.03 + (n % 2) * 0.48, 0.47 - (n // 2) * 0.38, 0.46, 0.34])
    draw_tunnel(ax, el, az, lw=0.8); draw_model(ax, PARTS, el, az); ax.autoscale_view()
    fig.text(0.03 + (n % 2) * 0.48 + 0.235, 0.855 - (n // 2) * 0.38, name, ha="center", fontsize=11, fontweight="bold")
footer(fig, "Same geometry as the CFD domain · flow along +x")
fig.savefig(f"{OUT}/06_tunnel_four_views.png", dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 7. blockage at three model scales (front view)
import json
import shutil
with open(os.path.join(HERE, "..", "results", "blockage_m1.json")) as fh:
    blockage_m1 = json.load(fh)["blockage_pct"]           # frontal-area blockage of the nominal model [%], from blockage.py
fig = new_figure()
header(fig, "Model size inside the test section for three scales",
       "View looking downstream · grey = nominal model (m = 1.0) · blockage = model frontal area / test-section area")
ref = MODEL
for n, m in enumerate((0.7, 1.0, 1.2)):
    tmp = os.path.join(STL, f"_m{m}")
    subprocess.run([sys.executable, os.path.join(HERE, "..", "geometry", "make_geometry.py"), tmp],
                   check=True, capture_output=True, env=dict(os.environ, WT_M=str(m)))
    sc = read_stl(os.path.join(tmp, "model.stl"))
    shutil.rmtree(tmp, ignore_errors=True)
    ax = fig.add_axes([0.02 + n * 0.325, 0.20, 0.32, 0.58]); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Rectangle((-0.285, -0.235), 0.57, 0.47, fc="#dcdcdc", ec="none"))
    ax.add_patch(Rectangle((-W_TS / 2, -H_TS / 2), W_TS, H_TS, fc="white", ec=INK, lw=2.2))
    if m != 1.0:                                           # ghost of the nominal model for scale
        for k in ("htail", "vtail", "wing", "fuselage"):
            for mir in (1, -1):
                t = ref[k][:, :, [1, 2]].copy(); t[:, :, 0] *= mir
                ax.add_collection(PolyCollection(t, facecolors="#bdbdbd", edgecolors="#bdbdbd", linewidths=0.3, alpha=0.6, zorder=2))
    for k in ("sting", "htail", "vtail", "wing", "fuselage"):
        for mir in (1, -1):
            t = sc[k][:, :, [1, 2]].copy(); t[:, :, 0] *= mir
            ax.add_collection(PolyCollection(t, facecolors=PART_COLOR[k], edgecolors=PART_COLOR[k], linewidths=0.3, zorder=3))
    ax.set_xlim(-0.285, 0.285); ax.set_ylim(-0.235, 0.235)
    tip = sc["wing"][:, :, 1].max()
    ax.text(0, 0.255, f"model scale m = {m:.1f}   ·   blockage {blockage_m1*m*m:.1f} %", ha="center", fontsize=13.5, fontweight="bold")
    ax.text(0, -0.255, f"span / width = {2*tip/W_TS:.2f}\n"
                       f"wing-tip to wall gap = {1000*(W_TS/2-tip):.0f} mm   ·   U = {50/m:.1f} m/s",
            ha="center", va="top", fontsize=10, color=INK2)
footer(fig, "Constant chord Reynolds number: the smaller model is run faster (U = 50 / m). Blockage scales with m².")
fig.savefig(f"{OUT}/07_blockage_by_model_scale.png", dpi=150)
plt.close(fig)
print("figures written to", os.path.abspath(OUT))
