#!/usr/bin/env python3
"""Flow-field and convergence figures from the finished sweep cases.

Reads   sweep/cases/<case>/postProcessing/coeffsWing, VTK/*/boundary/wing.vtp, metrics.json
Writes  docs/images/10_force_convergence.png, docs/images/11_wing_surface.png
Needs the wing patch VTK written by sweep/extract.py (foamToVTK).
"""
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import style

style.apply()
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(HERE, "..", "sweep", "cases")
OUT = os.path.join(HERE, "..", "docs", "images")
ORDER = ["free", "m0.70", "m0.85", "m1.00", "m1.10", "m1.20"]


def forces(case):
    f = max(glob.glob(f"{CASES}/{case}/postProcessing/coeffsAll/*/coefficient*.dat"), key=os.path.getmtime)
    names = [l.lstrip("#").split() for l in open(f) if l.startswith("# Time")][0]
    d = np.array([[float(x) for x in l.split()] for l in open(f) if l.strip() and not l.startswith("#")])
    q = json.load(open(f"{CASES}/{case}/metrics.json")).get("q_ratio_empty") or 1.0   # same reference as the results table
    return d[:, 0], d[:, names.index("Cl")] / q, d[:, names.index("Cd")] / q


def read_vtp(path):
    import xml.etree.ElementTree as ET
    piece = ET.parse(path).getroot().find(".//Piece")
    arr = lambda el: np.array(el.text.split(), dtype=float)
    pts = arr(piece.find("Points/DataArray")).reshape(-1, 3)
    pl = {d.get("Name"): d for d in piece.findall("Polys/DataArray")}
    conn = arr(pl["connectivity"]).astype(int); off = arr(pl["offsets"]).astype(int)
    polys = np.split(conn, off[:-1])
    cd = {d.get("Name"): arr(d).reshape(-1, int(d.get("NumberOfComponents", "1"))) for d in piece.findall("CellData/DataArray")}
    return pts, polys, cd


def convergence():
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.6)); fig.subplots_adjust(top=0.72, bottom=0.17, left=0.07, right=0.97, wspace=0.22)
    cols = {"free": style.INK, "m0.70": style.BLUE, "m0.85": style.AQUA, "m1.00": style.ORANGE, "m1.10": style.VIOLET, "m1.20": "#c0392b"}
    for c in ORDER:
        it, cl, cd = forces(c)
        for a, y in zip(ax, (cl, cd)):
            a.plot(it, y, color=cols[c], lw=1.4 if c != "free" else 2.0, label=c)
    for a, t in zip(ax, ("Lift coefficient C_L (half model, all surfaces)", "Drag coefficient C_D (half model, all surfaces)")):
        a.axvline(150, color=style.INK2, ls=":", lw=1); a.set_xlim(0, 1200); a.set_xlabel("Iteration"); a.set_title(t, fontsize=11, loc="left")
        a.grid(color=style.GRID); a.spines[["top", "right"]].set_visible(False)
    ax[0].set_ylim(0.2, 0.6); ax[1].set_ylim(0.01, 0.06)
    ax[0].text(155, 0.21, "switch to 2nd order", fontsize=8.5, color=style.INK2)
    ax[0].legend(ncol=3, fontsize=9, frameon=False, loc="upper right")
    style.header(fig, "Force convergence", "Forces are steady well before iteration 1200 in every case; the last 150 iterations are averaged")
    style.footer(fig, "Normalised by the measured empty-tunnel dynamic pressure, as in the results table. Dotted line: switch from first- to second-order schemes.")
    fig.savefig(f"{OUT}/10_force_convergence.png", dpi=150); plt.close(fig)


def wing_surface():
    cases = ["free", "m1.00", "m1.20"]
    fig, axs = plt.subplots(2, 3, figsize=(13, 8.6)); fig.subplots_adjust(top=0.80, bottom=0.12, left=0.05, right=0.93, hspace=0.12, wspace=0.05)
    for j, c in enumerate(cases):
        m = json.load(open(f"{CASES}/{c}/metrics.json"))
        U, qr = m["U_TS"], m.get("q_ratio_empty") or 1.0
        f = sorted(glob.glob(f"{CASES}/{c}/VTK/**/wing*.vtp", recursive=True))[-1]
        pts, polys, cd = read_vtp(f)
        scale = m["m"]
        up = []
        for i, p in enumerate(polys):
            v = pts[p]; w = np.roll(v, -1, axis=0)
            nz = np.sum(v[:, 0] * w[:, 1] - w[:, 0] * v[:, 1])     # z component of the Newell normal
            if nz > 0: up.append(i)
        verts = [pts[polys[i]][:, [1, 0]] / scale for i in up]
        cf = np.linalg.norm(cd["wallShearStress"][up], axis=1) / (0.5 * U ** 2 * qr); gm = cd["gammaInt"][up, 0]
        for i, (val, cmap, lim, lab) in enumerate(((cf, "viridis", (0, 0.012), "Skin friction C_f"), (gm, "magma_r", (0, 1), "Intermittency γ"))):
            pc = PolyCollection(verts, array=np.clip(val if i == 0 else val, *lim), cmap=cmap, edgecolors="face", linewidths=0.35); pc.set_clim(*lim)
            ax = axs[i, j]; ax.add_collection(pc); ax.autoscale(); ax.set_aspect("equal"); ax.invert_yaxis()
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values(): s.set_visible(False)
            if i == 0: ax.set_title("Free air (blockage about 0.1 %)" if c == "free" else f"Scale {scale:g}, blockage {2.3139 * scale ** 2:.1f} %", fontsize=11, loc="left")
            if j == 2:
                cb = fig.colorbar(pc, ax=axs[i, :], fraction=0.015, pad=0.02); cb.set_label(lab)
    style.header(fig, "Wing upper surface", "Skin friction (top row) and intermittency (bottom row), flow from top to bottom, span horizontal, model-scale coordinates")
    style.footer(fig, "Fields from iteration 1000. γ = 0 is laminar, γ = 1 fully turbulent. C_f = wall shear / (½U²), empty-tunnel q. Surface pressure is not shown because the cases use different pressure datums.")
    fig.savefig(f"{OUT}/11_wing_surface.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    convergence(); wing_surface(); print("flow figures written")
