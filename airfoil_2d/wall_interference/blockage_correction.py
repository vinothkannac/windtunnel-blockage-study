#!/usr/bin/env python3
"""Classical 2D closed-test-section correction of the tunnel polar, compared with the near-open domain (same mesh design).

Angles whose open-domain C_L still fluctuates (std > 0.02 over the last 500 iterations) are left out.

Formulas (Allen & Vincenti, NACA TR 782; Barlow, Rae & Pope; AGARD AG-336).  They were written from
memory and NOT checked against the sources: verify before relying on them.
    sigma  = pi^2/48 (c/h)^2
    eps_sb = pi/6 (1 + 1.2 t/c) A/h^2                    A = aerofoil section area
    eps_wb = c/(4h) Cd_u
    alpha  = alpha_u + sigma/(2 pi) (Cl_u + 4 Cm_u)      [rad]
    Cl     = Cl_u (1 - sigma - 2 eps)                    eps = eps_sb + eps_wb
    Cm     = Cm_u (1 - 2 eps) + sigma Cl/4
    Cd     = Cd_u (1 - 3 eps_sb - 2 eps_wb)
"""
import math
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import plotstyle as ps
from tunnel_case import C, HALF, surface

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
NAMES = ("Cl", "Cd", "Cm")

def polar(variant):
    rows = []
    for case in sorted((HERE / "cases").glob(f"{variant}_a*")):
        f = sorted((case / "postProcessing/coeffs").glob("*/coefficient*.dat"))[0]
        head = [l for l in f.read_text().splitlines() if l.startswith("#")][-1].lstrip("# ").split()
        d = np.loadtxt(f)[-500:]
        v = [d[:, head.index(n)] for n in ("Cl", "Cd", "CmPitch")]     # freestream is along x: wind axes
        rows.append([int(case.name.split("_a")[1])] + [x.mean() for x in v] + [x.std() for x in v])
    return np.array(rows)

def save(name, header, data):
    np.savetxt(OUT / name, data, delimiter=",", fmt="%.6g", header=header, comments="")

x = 0.5 * (1 - np.cos(np.linspace(0, math.pi, 400)))
outline = np.array([surface(s, 1) for s in x] + [surface(s, -1) for s in x[::-1]])
area = 0.5 * abs(np.dot(outline[:, 0], np.roll(outline[:, 1], -1)) - np.dot(outline[:, 1], np.roll(outline[:, 0], -1)))
h = 2 * HALF["tunnel"]
sigma = math.pi**2 / 48 * (C / h)**2
eps_sb = math.pi / 6 * (1 + 1.2 * 0.12) * area / h**2

tun, free = polar("tunnel"), polar("open")
good = (free[:, 4] < 0.02) & (tun[:, 4] < 0.02)
print("angles left out as unconverged:", tun[~good, 0])
tun, free = tun[good], free[good]
a, cl, cd, cm = tun[:, :4].T
eps_wb = C / (4 * h) * cd
eps = eps_sb + eps_wb
ac = a + np.degrees(sigma / (2 * math.pi) * (cl + 4 * cm))
clc = cl * (1 - sigma - 2 * eps)
cor = np.c_[ac, clc, cd * (1 - 3 * eps_sb - 2 * eps_wb), cm * (1 - 2 * eps) + sigma * clc / 4]

header = "alpha_deg,Cl,Cd,Cm,Cl_std,Cd_std,Cm_std"
save("tunnel_polar.csv", header, tun)
save("open_polar.csv", header, free)
save("tunnel_corrected.csv", "alpha_corrected_deg,Cl,Cd,Cm", cor)

# differences against open air at the same angle, before and after correction
rows = []
for i in range(len(a)):
    for j, name in enumerate(NAMES):
        raw, ref_raw = tun[i, 1 + j], np.interp(a[i], free[:, 0], free[:, 1 + j])
        c, ref = cor[i, 1 + j], np.interp(cor[i, 0], free[:, 0], free[:, 1 + j])
        rows.append(f"{a[i]:g},{name},{raw:.5f},{ref_raw:.5f},{raw - ref_raw:.5f},{cor[i, 0]:.3f},{c:.5f},{ref:.5f},{c - ref:.5f}")
(OUT / "comparison.csv").write_text("alpha_deg,quantity,tunnel,open,difference,alpha_corrected_deg,"
                                    "tunnel_corrected,open_at_corrected_alpha,difference_corrected\n" + "\n".join(rows) + "\n")
print(f"c/h={C/h:.4f} sigma={sigma:.5f} eps_sb={eps_sb:.5f} eps_wb={eps_wb.min():.5f}..{eps_wb.max():.5f}")
print("\n".join(rows))

fig, ax = ps.figure(1, 3, 5.6, "Effect of tunnel walls, and what the classical correction removes",
                    f"2D NACA 2412, steady · Re = 2.1e5 · chord / tunnel height = {C/h:.3f} · walls against a near-open 1.2 m domain",
                    "Same mesh design for both domains: use the differences, not the absolute values. "
                    "Correction formulas written from memory, not checked against the sources.")
for j, (title, sym) in enumerate((("Lift", "$C_L$"), ("Drag", "$C_D$"), ("Pitching moment about c/4", "$C_M$"))):
    ax[j].plot(free[:, 0], free[:, 1 + j], "o-", color=ps.INK, ms=6, lw=1.8, label="near-open domain")
    ax[j].plot(a, tun[:, 1 + j], "s-", color=ps.BLUE, ms=6, lw=1.8, label="between tunnel walls")
    ax[j].plot(cor[:, 0], cor[:, 1 + j], "^--", color=ps.ORANGE, ms=7, lw=1.8, label="tunnel, corrected")
    ax[j].set(title=title, xlabel="angle of attack [deg]", ylabel=sym, xticks=a)
ps.legend(fig, ax[0])
fig.savefig(OUT / "blockage_comparison.png")
