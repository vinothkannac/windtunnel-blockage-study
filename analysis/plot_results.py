#!/usr/bin/env python3
"""Result figures and tables from the finished sweep and the calibration runs.

    python3 plot_results.py

Reads   sweep/cases/*/metrics.json                 (written by sweep/extract.py)
        results/calibration/*_centreline.csv        (empty-tunnel and empty free-air duct probes)
Writes  docs/images/08_empty_tunnel_calibration.png
        docs/images/09_results_summary.png
        results/sweep_metrics.csv, results/sweep_metrics.json

Every plotted marker is a simulated design.  Lines only connect simulated points, and no fit or
interpolation is drawn, because with five points a fitted curve would suggest more than the data support.
"""
import csv
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "geometry"))
import style                                                  # noqa: E402
from style import INK, INK2, GRID, SURFACE, BLUE, ORANGE, AQUA, VIOLET, header, footer, clean_axes   # noqa: E402
from params import PIVOT_X, PIVOT_BODY_X, FUS_L, X_TS0, X_TS1                                           # noqa: E402

style.apply()
OUT = os.path.join(HERE, "..", "docs", "images")
RES = os.path.join(HERE, "..", "results")
with open(os.path.join(RES, "blockage_m1.json")) as fh:
    B1 = json.load(fh)["blockage_pct"]


def read_profile(name):
    with open(os.path.join(RES, "calibration", f"{name}_centreline.csv")) as fh:
        rows = list(csv.DictReader(fh))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


# ---------------------------------------------------------------- 1. empty-tunnel calibration
tun, duct = read_profile("empty_tunnel"), read_profile("empty_freeair_duct")
nose, tail = PIVOT_X - PIVOT_BODY_X, PIVOT_X - PIVOT_BODY_X + FUS_L

fig = plt.figure(figsize=(16, 9), facecolor=SURFACE)
header(fig, "Empty-tunnel calibration: what the model actually sees",
       "Centreline probes in the empty tunnel and in the empty free-air duct, same turbulence model and inlet intensity, "
       "k-ω SST with transition model")
axU = fig.add_axes([0.07, 0.14, 0.40, 0.66]); axK = fig.add_axes([0.56, 0.14, 0.40, 0.66])
for ax in (axU, axK):
    ax.axvspan(nose, tail, color=BLUE, alpha=0.10, lw=0)
    clean_axes(ax); ax.set_xlabel("distance from the tunnel inlet  x  [m]", fontsize=10, color=INK2)
axU.plot(tun["x_m"], tun["U_mps"], "-o", color=BLUE, lw=2.2, ms=8, mec="white", mew=1.5)
axU.axhline(50.0, color=INK, lw=1.0, ls="--")
axU.text(0.12, 50.0, "nominal test-section speed 50 m/s", fontsize=9.5, color=INK2, va="bottom")
i_p = int(np.argmin(abs(tun["x_m"] - PIVOT_X)))
axU.annotate(f"{tun['U_mps'][i_p]:.1f} m/s at the pivot\n+{100 * (tun['U_mps'][i_p] / 50 - 1):.1f} % speed\n+{100 * ((tun['U_mps'][i_p] / 50) ** 2 - 1):.1f} % dynamic pressure",
             (tun["x_m"][i_p], tun["U_mps"][i_p]), xytext=(1.55, 30), fontsize=10.5, color=INK,
             arrowprops=dict(arrowstyle="->", color=INK2, lw=0.9))
axU.set_ylabel("centreline speed  [m/s]", fontsize=10, color=INK2); axU.set_title("Speed along the empty tunnel", fontsize=12.5, fontweight="bold", loc="left")
axK.plot(tun["x_m"], tun["k_m2ps2"], "-o", color=BLUE, lw=2.2, ms=8, mec="white", mew=1.5)
axK.plot(duct["x_m"], duct["k_m2ps2"], "-s", color=ORANGE, lw=2.2, ms=7, mec="white", mew=1.5)
axK.text(1.42, 0.0495, "empty tunnel (contraction amplifies k)", fontsize=10, color=INK, va="center")
axK.plot([1.25, 1.38], [0.0495, 0.0495], "-", color=BLUE, lw=2.2)
axK.text(1.42, 0.0465, "empty free-air duct, inlet tuned to match", fontsize=10, color=INK, va="center")
axK.plot([1.25, 1.38], [0.0465, 0.0465], "-", color=ORANGE, lw=2.2)
axK.set_ylabel("turbulent kinetic energy  k  [m²/s²]", fontsize=10, color=INK2)
axK.set_ylim(0, 0.052)
axK.set_title("Freestream turbulence along the centreline", fontsize=12.5, fontweight="bold", loc="left")
i_n = int(np.argmin(abs(tun["x_m"] - nose)))
axK.annotate(f"at the model nose (x = {nose:.2f} m):\ntunnel k = {tun['k_m2ps2'][i_n]:.4f}\nfree-air duct k = {duct['k_m2ps2'][i_n]:.4f}\nTu = {tun['Tu_percent'][i_n]:.2f} %",
             (nose, tun["k_m2ps2"][i_n]), xytext=(1.3, 0.004), fontsize=10, color=INK, arrowprops=dict(arrowstyle="->", color=INK2, lw=0.9))
for ax in (axU, axK):
    ax.text((nose + tail) / 2, ax.get_ylim()[0] + 0.02 * (ax.get_ylim()[1] - ax.get_ylim()[0]), "model\nlocation", ha="center", va="bottom", fontsize=9, color=INK2)
footer(fig, "Shaded band = fuselage position at m = 1.  The empty-tunnel k and speed fix the free-air inlet values and the dynamic pressure used "
            "for the tunnel force coefficients.  Probe values are the mean of the converged field (600 iterations).")
fig.savefig(os.path.join(OUT, "08_empty_tunnel_calibration.png"), dpi=150)
plt.close(fig)

# ---------------------------------------------------------------- 2. sweep results
runs = {}
for f in glob.glob(os.path.join(HERE, "..", "sweep", "cases", "*", "metrics.json")):
    d = json.load(open(f))
    runs[d["name"]] = d
free = runs.get("free")
if not free:
    print("no free-air metrics yet; skipping the results figure")
    sys.exit(0)
rows = []
for name, d in sorted(runs.items(), key=lambda kv: (kv[1]["m"], kv[0])):
    if name == "free":
        continue
    rows.append({"case": name, "m": d["m"], "blockage_pct": B1 * d["m"] ** 2, "span_over_width": d["span_over_width"],
                 "U_TS_mps": d["U_TS"], "CL": d["CL"], "CD": d["CD"], "CM": d["CM"],
                 "dCL_pct": 100 * (d["CL"] / free["CL"] - 1), "dCD_pct": 100 * (d["CD"] / free["CD"] - 1),
                 "gamma_upper_wing_mean": d["gamma_up_mean"], "separated_area_fraction": d["sep_frac"],
                 "tip_lift_share": d["tip_lift_share"], "CL_std_last150": d["CL_sd"]})
free_row = {"case": "free", "CL": free["CL"], "CD": free["CD"], "CM": free["CM"], "gamma_upper_wing_mean": free["gamma_up_mean"],
            "separated_area_fraction": free["sep_frac"], "tip_lift_share": free["tip_lift_share"], "CL_std_last150": free["CL_sd"]}
with open(os.path.join(RES, "sweep_metrics.csv"), "w", newline="") as fh:
    keys = list(rows[0].keys())
    w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows); w.writerow({k: free_row.get(k, "") for k in keys})
json.dump({"free_air": free_row, "tunnel": rows}, open(os.path.join(RES, "sweep_metrics.json"), "w"), indent=1)

x = np.array([r["blockage_pct"] for r in rows])
fig = plt.figure(figsize=(16, 9), facecolor=SURFACE)
header(fig, "Effect of blockage on lift, drag and wing flow state",
       "Five model scales at constant Re_c = 2.1e5, closed test section; change relative to the free-air reference of the same model")
panels = ((0.06, "dCL_pct", BLUE, "Lift coefficient CL", "change vs free air  [%]"),
          (0.385, "dCD_pct", ORANGE, "Drag coefficient CD", "change vs free air  [%]"))
for left, key, col, title, ylab in panels:
    ax = fig.add_axes([left, 0.42, 0.26, 0.38]); clean_axes(ax)
    y = np.array([r[key] for r in rows])
    ax.axhline(0, color=INK, lw=0.9); ax.text(x.max() + 0.12, 0, " free air", fontsize=9, color=INK2, va="bottom", ha="right")
    ax.plot(x, y, "-", color=col, lw=2.2); ax.plot(x, y, "o", color=col, ms=9, mec="white", mew=1.6)
    for xi, yi in ((x[0], y[0]), (x[-1], y[-1])):
        ax.annotate(f"{yi:+.1f} %", (xi, yi), xytext=(0, 11 if key == "dCL_pct" else -19), textcoords="offset points", ha="center", fontsize=10.5, fontweight="bold")
    lo, hi = min(y.min(), 0), max(y.max(), 0); pad = 0.2 * (hi - lo or 1)
    ax.set_ylim(lo - pad, hi + pad); ax.set_xlim(x.min() - 0.2, x.max() + 0.2)
    ax.set_title(title, fontsize=12.5, fontweight="bold", loc="left"); ax.set_ylabel(ylab, fontsize=10, color=INK2)
    ax.set_xlabel("frontal-area blockage  [%]", fontsize=10, color=INK2)
ax = fig.add_axes([0.715, 0.42, 0.26, 0.38]); clean_axes(ax)
for key, col, lab, ty in (("gamma_upper_wing_mean", AQUA, "mean intermittency γ (0 laminar, 1 turbulent)", 0.62),
                          ("separated_area_fraction", VIOLET, "separated area fraction", 0.36)):
    y = np.array([r[key] for r in rows])
    ax.plot(x, y, "-o", color=col, lw=2.2, ms=9, mec="white", mew=1.6)
    ax.plot([x.min() - 0.1, x.min() + 0.1], [ty, ty], "-", color=col, lw=2.2)
    ax.text(x.min() + 0.17, ty, lab, fontsize=9.5, color=INK, va="center")
ax.set_ylim(0, 1); ax.set_xlim(x.min() - 0.2, x.max() + 0.2)
ax.set_title("Wing flow state (upper surface)", fontsize=12.5, fontweight="bold", loc="left")
ax.set_ylabel("fraction  [–]", fontsize=10, color=INK2); ax.set_xlabel("frontal-area blockage  [%]", fontsize=10, color=INK2)
# table of the numbers behind the plots
cols = ["case", "blockage %", "span/width", "CL", "CD", "CM", "ΔCL %", "ΔCD %", "γ mean", "sep. area", "tip lift share"]
cell = [[r["case"], f"{r['blockage_pct']:.2f}", f"{r['span_over_width']:.2f}", f"{r['CL']:.4f}", f"{r['CD']:.4f}", f"{r['CM']:.4f}",
         f"{r['dCL_pct']:+.1f}", f"{r['dCD_pct']:+.1f}", f"{r['gamma_upper_wing_mean']:.3f}", f"{r['separated_area_fraction']:.4f}", f"{r['tip_lift_share']:.3f}"] for r in rows]
cell.append(["free air", "~0.1", "–", f"{free['CL']:.4f}", f"{free['CD']:.4f}", f"{free['CM']:.4f}", "0", "0", f"{free['gamma_up_mean']:.3f}", f"{free['sep_frac']:.4f}", f"{free['tip_lift_share']:.3f}"])
tb = fig.add_axes([0.06, 0.09, 0.91, 0.25]); tb.axis("off")
t = tb.table(cellText=cell, colLabels=cols, loc="center", cellLoc="center")
t.auto_set_font_size(False); t.set_fontsize(10); t.scale(1, 1.55)
for (r, c), cl in t.get_celld().items():
    cl.set_edgecolor(GRID); cl.set_linewidth(0.8)
    if r == 0:
        cl.set_facecolor("#f3f3f3"); cl.set_text_props(fontweight="bold", color=INK)
    else:
        cl.set_text_props(color=INK)
footer(fig, "Half-model coefficients (reference area = half wing area).  Tunnel coefficients use the measured empty-tunnel dynamic pressure at the model; "
            "free air uses its own.  Markers = simulated designs; no fit or interpolation is drawn.")
fig.savefig(os.path.join(OUT, "09_results_summary.png"), dpi=150)
plt.close(fig)
print("figures and tables written")
