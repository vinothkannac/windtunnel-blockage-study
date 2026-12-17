#!/usr/bin/env python3
"""Zero-phase low-pass filtering, power spectra and an uncertainty budget for the inflow ramps.

Numpy only.  Inputs: ../inflow_ramp/results/ (ramp histories, steady polar, time-step check).
"""
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import plotstyle as ps
from filters import F_CUT, lowpass

HERE = Path(__file__).resolve().parent
RAMP, OUT = HERE.parent / "inflow_ramp/results", HERE / "results"
OUT.mkdir(exist_ok=True)
C, U = 0.0625014, 50.0
T_HOLD = 10 * C / U                  # duration of the 16 deg hold at the end of each ramp

def welch(x, fs, nseg):
    """One-sided PSD: Hann window, 50 % overlap, linear detrend per segment."""
    w = np.hanning(nseg)
    t = np.arange(nseg)
    p = []
    for i in range(0, len(x) - nseg + 1, nseg // 2):
        s = x[i:i + nseg]
        s = s - np.polyval(np.polyfit(t, s, 1), t)
        p.append(np.abs(np.fft.rfft(s * w))**2)
    p = np.mean(p, axis=0) / (fs * np.sum(w**2))
    p[1:-1] *= 2
    return np.fft.rfftfreq(nseg, 1 / fs), p

names = ("Cl", "Cd", "Cm")
fig, ax = ps.figure(3, 2, 11.5, "Filtered force histories and spectra of the ramps",
                    "2D NACA 2412 · Re = 2.1e5 · left: 4 kHz zero-phase low-pass · right: Welch spectra of the raw signal during the 16° hold",
                    "St = f c / U. Spectral resolution St = 0.2, from a short hold of 10 convective times.")
noise, hold_rows = {}, []
for col, k in enumerate(("0.01", "0.04")):
    d = np.loadtxt(RAMP / f"ramp_k{k}.csv", delimiter=",", skiprows=1)
    t = d[:, 0]
    fs = 1 / np.median(np.diff(t))
    filt = d.copy()
    for j, name in enumerate(names):
        filt[:, 2 + j] = lowpass(d[:, 2 + j], fs, F_CUT)
        res = d[:, 2 + j] - filt[:, 2 + j]
        noise[k, name] = np.sqrt(np.mean(res[t > 0.0025]**2))
        ax[j, 0].plot(t * U / C, filt[:, 2 + j], lw=1.8, color=(ps.BLUE, ps.ORANGE)[col], label=f"ramp k = {k}")
        ax[j, 0].set(xlabel="time t U / c", ylabel=("$C_L$", "$C_D$", "$C_M$")[j], title=("Lift", "Drag", "Pitching moment")[j])
        hold = t > t[-1] - T_HOLD
        f, p = welch(d[hold, 2 + j], fs, hold.sum() // 2)
        ax[j, 1].loglog(f[1:] * C / U, p[1:], lw=1.6, color=(ps.BLUE, ps.ORANGE)[col])
        ax[j, 1].set(xlabel="Strouhal number St", ylabel="PSD [1/Hz]", xlim=(0.4, 30), title=("Lift", "Drag", "Pitching moment")[j] + " spectrum")
        shown = p[(f * C / U >= 0.4) & (f * C / U <= 30)]
        low, high = ax[j, 1].get_ylim() if col else (np.inf, 0)
        ax[j, 1].set_ylim(min(low, shown.min() / 2), max(high, shown.max() * 8))
        above = np.flatnonzero(f * C / U > 1.0)          # skip the slow drift after the ramp
        peak = above[np.argmax(p[above])]
        hold_rows.append(f"{k},{name},{filt[hold, 2+j].mean():.5f},{filt[hold, 2+j][-1]:.5f},"
                         f"{d[hold, 2+j].std():.5f},{f[peak]*C/U:.3f},{(f[1]-f[0])*C/U:.3f}")
    np.savetxt(OUT / f"ramp_k{k}_filtered.csv", filt, delimiter=",", fmt="%.8g", header="t_s,alpha_deg,Cl,Cd,Cm", comments="")
for a in ax[:, 1]:
    a.axvline(2.0, color=ps.INK2, ls=":", lw=1.2, zorder=0)
    a.text(2.15, 0.95, "St ≈ 2", transform=a.get_xaxis_transform(), color=ps.INK2, va="top", fontsize=10)
ps.legend(fig, ax[0, 0])
fig.savefig(OUT / "filtered_and_psd.png")
(OUT / "hold_statistics.csv").write_text("k,quantity,mean,final,std,peak_St,St_resolution\n" + "\n".join(hold_rows) + "\n")

# ---------------------------------------------------------------- uncertainty of (ramp - quasi-steady)
steady = np.loadtxt(RAMP / "steady_polar.csv", delimiter=",", skiprows=1)
cmp_ = [l.split(",") for l in (RAMP / "comparison.csv").read_text().splitlines()[1:]]
tstep = {(int(r[0]), r[1]): abs(float(r[4])) for r in
         (l.split(",") for l in (RAMP / "timestep_check.csv").read_text().splitlines()[1:])}
# offset between the unsteady and the steady solver before the ramp starts (same mesh, 0 deg)
d = np.loadtxt(RAMP / "ramp_k0.04.csv", delimiter=",", skiprows=1)
pre = (d[:, 0] > 0.0015) & (d[:, 0] < 0.0025)
offset = {n: abs(d[pre, 2 + j].mean() - steady[0, 1 + j]) for j, n in enumerate(names)}
rows = ["k,alpha_deg,quantity,difference,u_iterative,u_filter_noise,u_timestep,u_solver_offset,U_total,exceeds_2x_U_excluding_mesh"]
for k, a, q, unsteady, qs, diff in cmp_:
    j = names.index(q)
    it = np.interp(int(a), steady[:, 0], steady[:, 4 + j])
    parts = [it, noise[k, q], tstep[int(a), q], offset[q]]
    total = float(np.sqrt(np.sum(np.square(parts))))
    rows.append(f"{k},{a},{q},{float(diff):.5f}," + ",".join(f"{x:.5f}" for x in parts)
                + f",{total:.5f},{'yes' if abs(float(diff)) > 2 * total else 'no'}")
(OUT / "uncertainty.csv").write_text("\n".join(rows) + "\n")
print("\n".join(hold_rows))
print("\n".join(rows))
