#!/usr/bin/env python3
"""NASA TMR 2D NACA 0012 check of the set-up (Re = 6e6, incompressible, k-omega SST).

    naca0012.py <dir> <alpha> <variant>     variant: limited | relaxed | linear | linear_relaxed

Reference (tmbwg.github.io/turbmodels, SSTm, 897x257 grid, M 0.15):
    alpha 0: CD 0.0081;  alpha 10: CL 1.078-1.084, CD 0.0124;  alpha 15: CL 1.507-1.511, CD 0.0219-0.0228
"""
import math, re, shutil, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import airfoil_case as d1

def surface(x, side):            # TMR closed NACA 0012
    y = 0.594689181 * (0.298222773 * math.sqrt(x) - 0.127125232 * x - 0.357907906 * x**2
                       + 0.291984971 * x**3 - 0.105174606 * x**4)
    return x * d1.C, side * max(y, 0.0) * d1.C

d1.surface = surface
d1.R = 100 * d1.C
d1.NU = d1.U * d1.C / 6e6
d1.Y1, d1.YW = 4e-7, 2e-3
d1.OM_IN = 5 * d1.U / d1.C                                   # low freestream turbulence
d1.K_IN = 0.009 * d1.NU * d1.OM_IN

def relax(case):
    f = case / "system/fvSolution"
    s = f.read_text().replace("consistent yes;", "consistent no;")
    f.write_text(re.sub(r"relaxationFactors.*", 'relaxationFactors { fields { p 0.3; } equations { U 0.6; ".*" 0.5; } }', s))

def build(case, alpha, variant):
    shutil.rmtree(case, ignore_errors=True)
    d1.steady(case, alpha)
    if "relaxed" in variant:
        relax(case)
    ctl = case / "system/controlDict"
    ctl.write_text(ctl.read_text().replace("endTime 2000", "endTime 6000").replace("writeInterval 2000", "writeInterval 500")
                   .replace("startFrom startTime", "startFrom latestTime"))
    if variant.startswith("linear"):
        f = case / "system/fvSchemes"
        s = f.read_text().replace("gradSchemes { default cellLimited Gauss linear 1; }",
                                  "gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; "
                                  "grad(k) cellLimited Gauss linear 1; grad(omega) cellLimited Gauss linear 1; }")
        shutil.copy(f, case / "system/fvSchemes.limited")
        (case / "system/fvSchemes.main").write_text(s)
        up = re.sub(r"Gauss (linearUpwind grad\(U\)|limitedLinear 1);", "Gauss upwind;", f.read_text())
        f.write_text(up)                                     # first-order start, see solve()
        (case / "startup").write_text("500\n")

def solve(case):
    """blockMesh, then simpleFoam; 'linear' variants run 500 first-order iterations before switching."""
    import subprocess
    sh = lambda c: subprocess.run(c, shell=True, cwd=case)
    sh("blockMesh > log.blockMesh")
    if (case / "startup").exists():
        ctl = case / "system/controlDict"
        full = ctl.read_text()
        ctl.write_text(full.replace("endTime 6000", "endTime 500"))
        sh("simpleFoam > log.startup 2>&1")
        ctl.write_text(full)
        shutil.copy(case / "system/fvSchemes.main", case / "system/fvSchemes")
    sh("simpleFoam > log.simpleFoam 2>&1")

if __name__ == "__main__":
    case = Path(sys.argv[1]).resolve()
    build(case, float(sys.argv[2]), sys.argv[3])
    solve(case)
