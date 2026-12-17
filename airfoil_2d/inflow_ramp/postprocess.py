#!/usr/bin/env python3
"""Rotate body-axis forces into wind axes; compare the ramps with the quasi-steady (steady polar) values."""
import math
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from airfoil_case import alpha_of
import plotstyle as ps

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
NAMES = ("Cl", "Cd", "Cm")

def load(case):
    """time, Cl, Cd (mesh axes) and Cm from forceCoeffs."""
    f = sorted((case / "postProcessing/coeffs").glob("*/coefficient*.dat"))[0]
    head = [l for l in f.read_text().splitlines() if l.startswith("#")][-1].lstrip("# ").split()
    d = np.loadtxt(f)
    return d[:, 0], d[:, head.index("Cl")], d[:, head.index("Cd")], d[:, head.index("CmPitch")]

def wind_axes(fy, fx, alpha_deg):
    a = np.radians(alpha_deg)
    return fy * np.cos(a) - fx * np.sin(a), fx * np.cos(a) + fy * np.sin(a)

def main():
    steady = []
    for case in sorted((HERE / "cases").glob("a[0-9]*")):
        alpha = int(case.name[1:])
        it, fy, fx, cm = load(case)
        cl, cd = wind_axes(fy, fx, alpha)
        last = slice(-500, None)
        steady.append([alpha] + [v[last].mean() for v in (cl, cd, cm)] + [v[last].std() for v in (cl, cd, cm)])
    steady = np.array(steady)
    np.savetxt(OUT / "steady_polar.csv", steady, delimiter=",", fmt="%.6g",
               header="alpha_deg,Cl,Cd,Cm,Cl_std,Cd_std,Cm_std", comments="")
    print(open(OUT / "steady_polar.csv").read())

    fig, ax = ps.figure(1, 3, 5.6, "Ramped inflow angle against quasi-steady values",
                        "2D NACA 2412 · Re = 2.1e5 · k-ω SST · inflow angle ramped from 0° to 16° at reduced rate k = α̇c/2U",
                        "One mesh, fully turbulent, no experimental comparison: read the trends, not the absolute values. "
                        "Quasi-steady = steady polar, joined between the simulated angles.")
    TITLES = (("Lift", "$C_L$"), ("Drag", "$C_D$"), ("Pitching moment about c/4", "$C_M$"))
    for i, (title, sym) in enumerate(TITLES):
        ax[i].errorbar(steady[:, 0], steady[:, 1 + i], steady[:, 4 + i], fmt="o-", color=ps.INK, ms=5, lw=1.6, label="quasi-steady")
        ax[i].set(title=title, xlabel="inflow angle [deg]", ylabel=sym, xticks=range(0, 17, 4))

    rows = []
    for case in sorted((HERE / "cases").glob("ramp_k*")):
        k, rate, t0, ta = map(float, (case / "ramp.txt").read_text().split())
        t, fy, fx, cm = load(case)
        alpha = np.array([alpha_of(x, rate, t0, ta) for x in t])
        cl, cd = wind_axes(fy, fx, alpha)
        np.savetxt(OUT / f"{case.name}.csv", np.c_[t, alpha, cl, cd, cm], delimiter=",", fmt="%.8g",
                   header="t_s,alpha_deg,Cl,Cd,Cm", comments="")
        m = (t > t0) & (alpha < 15.999)
        for i, v in enumerate((cl, cd, cm)):
            ax[i].plot(alpha[m], v[m], lw=2, color=ps.BLUE if k < 0.02 else ps.ORANGE, label=f"ramp k = {k:g}")
        for a in (4, 8, 12, 15):
            for i, v in enumerate((cl, cd, cm)):
                u, qs = np.interp(a, alpha[m], v[m]), np.interp(a, steady[:, 0], steady[:, 1 + i])
                rows.append(f"{k:g},{a},{NAMES[i]},{u:.5f},{qs:.5f},{u - qs:.5f}")
    ps.legend(fig, ax[0])
    fig.savefig(OUT / "ramp_vs_quasisteady.png")
    (OUT / "comparison.csv").write_text("k,alpha_deg,quantity,unsteady,quasi_steady,difference\n" + "\n".join(rows) + "\n")
    print("\n".join(rows))

    # time-step check: k = 0.04 repeated with half the time step
    chk, base = HERE / "cases/dtcheck_k0.04", OUT / "ramp_k0.04.csv"
    if chk.exists():
        k, rate, t0, ta = map(float, (chk / "ramp.txt").read_text().split())
        t, fy, fx, cm = load(chk)
        al = np.array([alpha_of(x, rate, t0, ta) for x in t])
        fine = (*wind_axes(fy, fx, al), cm)
        ref = np.loadtxt(base, delimiter=",", skiprows=1)
        lines = ["alpha_deg,quantity,dt_4us,dt_2us,difference"]
        for a in (4, 8, 12, 15):
            for i, name in enumerate(NAMES):
                m, mr = (t > t0) & (al < 15.999), (ref[:, 0] > t0) & (ref[:, 1] < 15.999)
                u, f = np.interp(a, ref[mr, 1], ref[mr, 2 + i]), np.interp(a, al[m], fine[i][m])
                lines.append(f"{a},{name},{u:.5f},{f:.5f},{f - u:.5f}")
        (OUT / "timestep_check.csv").write_text("\n".join(lines) + "\n")
        print("\n".join(lines))


if __name__ == "__main__":
    main()
