#!/usr/bin/env python3
"""Steady 2D NACA 2412 between tunnel walls ("tunnel") or three times further away ("open", near free air), k-omega SST.

    tunnel_case.py <dir> tunnel|open <alpha_deg>

The aerofoil is rotated about its quarter chord and the freestream stays along x, because a flow between
walls cannot be turned.  Both variants use the same mesh builder; only the half height differs
(0.2 m = base-study test section; "open" is a 3x taller domain, 0.6 m).  Tunnel walls are slip walls: no wall boundary layer,
so the difference from "open" is blockage and wall interference only.
"""
import math, os, shutil, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import airfoil_case as d1
from airfoil_case import C, SPAN, Y1, NN, NF, NA, NW, surface, ratio, write

HALF = {"tunnel": 0.2, "open": 0.6}
EXTENT = {"tunnel": (10 * C, 20 * C), "open": (10 * C, 20 * C)}   # inlet ahead of / outlet behind c/4

YW = 2e-3      # first cell at the outlet end of the wake (thickens downstream; needed to converge)

def block_mesh(alpha, h, up_len, down_len):
    ca, sa = math.cos(math.radians(alpha)), math.sin(math.radians(alpha))
    def rot(p):                  # nose up about the quarter chord
        x, y = p[0] - 0.25 * C, p[1]
        return (0.25 * C + x * ca + y * sa, -x * sa + y * ca)
    xs = 0.3
    te, le = rot((C, 0)), rot((0, 0))
    up, lo = rot(surface(xs, 1)), rot(surface(xs, -1))
    xin, xout = 0.25 * C - up_len, 0.25 * C + down_len
    x_split = up[0]              # where the curved inlet meets the walls
    def inlet(s, side):          # s = 0 on the centreline, 1 at the wall
        a = 0.5 * math.pi * s
        return (x_split - (x_split - xin) * math.cos(a)**0.7, side * h * math.sin(a)**0.7)
    P = [te, le, up, lo, inlet(0, 1), inlet(1, 1), (te[0], h), inlet(1, -1), (te[0], -h),
         (xout, te[1]), (xout, h), (xout, -h)]
    n = len(P)
    pt = lambda p, z: f"({p[0]:.9g} {p[1]:.9g} {z:.9g})"
    verts = "\n".join(pt(p, z) for z in (0, SPAN) for p in P)
    nose, aft = 0.15, "((0.5 0.5 4) (0.5 0.5 0.25))"
    blocks = [((2, 0, 6, 5), NA, aft), ((1, 2, 5, 4), NF, f"{1/nose:.6g}"),
              ((3, 1, 4, 7), NF, f"{nose}"), ((0, 3, 7, 8), NA, aft),
              ((9, 0, 8, 11), NW, f"{1/60:.6g}"), ((0, 9, 10, 6), NW, "60")]
    # wall-normal grading: same first cell on each side of each radial edge
    d = lambda a, b: math.dist(P[a], P[b])
    out = []
    for (a, b, c, e), ns, gs in blocks:
        ids = [a, b, c, e, a + n, b + n, c + n, e + n]
        g0 = ratio(YW if a == 9 else Y1, d(a, e), NN)      # vertex 9 = wake line at the outlet
        g1 = ratio(YW if b == 9 else Y1, d(b, c), NN)
        out.append(f"hex ({' '.join(map(str, ids))}) ({ns} {NN} 1) "
                   f"edgeGrading ({gs} {gs} {gs} {gs} {g0:.6g} {g1:.6g} {g1:.6g} {g0:.6g} 1 1 1 1)")
    def stations(a, b, m=80):
        return [a + (b - a) * 0.5 * (1 - math.cos(math.pi * i / m)) for i in range(1, m)]
    edges = []
    for z, o in ((0, 0), (SPAN, n)):
        for a, b, x0, x1, s in ((0, 2, 1, xs, 1), (2, 1, xs, 0, 1), (1, 3, 0, xs, -1), (3, 0, xs, 1, -1)):
            pts = " ".join(pt(rot(surface(x, s)), z) for x in stations(x0, x1))
            edges.append(f"polyLine {a+o} {b+o} ({pts})")
        for a, b, side, ss in ((4, 5, 1, [i / 40 for i in range(1, 40)]), (4, 7, -1, [i / 40 for i in range(1, 40)])):
            edges.append(f"polyLine {a+o} {b+o} ({' '.join(pt(inlet(s, side), z) for s in ss)})")
    face = lambda a, b: f"({a} {b} {b+n} {a+n})"
    patches = {
        "airfoil": ("wall", [face(0, 2), face(2, 1), face(1, 3), face(3, 0)]),
        "farfield": ("patch", [face(5, 4), face(4, 7)]),
        "walls": ("patch", [face(6, 5), face(10, 6), face(7, 8), face(8, 11)]),
        "outlet": ("patch", [face(9, 10), face(11, 9)]),
    }
    bnd = "\n".join(f"{k} {{ type {t}; faces ({' '.join(f)}); }}" for k, (t, f) in patches.items())
    return (f"scale 1;\nvertices (\n{verts}\n);\nblocks (\n" + "\n".join(out) + "\n);\nedges (\n"
            + "\n".join(edges) + f"\n);\nboundary (\n{bnd}\n);\n")

def build(case, variant, alpha):
    shutil.rmtree(case, ignore_errors=True)
    d1.block_mesh = lambda: block_mesh(alpha, HALF[variant], *EXTENT[variant])
    d1.steady(case, 0.0)                       # inflow-ramp solver settings, freestream along x
    f = case / "system/controlDict"
    f.write_text(f.read_text().replace("endTime 2000", "endTime 4000").replace("writeInterval 2000", "writeInterval 4000"))
    for name, wall in (("U", "slip"), ("p", "zeroGradient"), ("k", "zeroGradient"),
                       ("omega", "zeroGradient"), ("nut", "calculated; value uniform 0")):
        f = case / "0" / name
        f.write_text(f.read_text().replace("outlet {", f"walls {{ type {wall}; }}\noutlet {{"))

if __name__ == "__main__":
    build(Path(sys.argv[1]).resolve(), sys.argv[2], float(sys.argv[3]))
