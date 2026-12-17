#!/usr/bin/env python3
"""Mesh and scheme sensitivity of the NACA 0012 check at 10 deg (run naca0012.py ... limited first).

    naca0012_sensitivity.py <name>     coarse | fine | gradp | gradlin
"""
import shutil, subprocess, sys
from pathlib import Path
import naca0012 as v

name = sys.argv[1]
case = Path(__file__).resolve().parent / f"cases/a10_{name}"
if name in ("coarse", "fine"):
    s = {"coarse": 1 / 1.5, "fine": 1.5}[name]
    for n in ("NN", "NF", "NA", "NW"):
        setattr(v.d1, n, round(getattr(v.d1, n) * s))
    v.d1.Y1 /= s
    v.build(case, 10.0, "limited")
    v.solve(case)
else:                                   # restart the converged run with a less limited gradient
    shutil.rmtree(case, ignore_errors=True)
    shutil.copytree(case.parent / "a10_limited", case, ignore=shutil.ignore_patterns("postProcessing", "log.*"))
    grads = {"gradp": "default Gauss linear; grad(U) cellLimited Gauss linear 1; grad(k) cellLimited Gauss linear 1; "
                      "grad(omega) cellLimited Gauss linear 1;",
             "gradlin": "default Gauss linear;"}[name]
    f = case / "system/fvSchemes"
    f.write_text(f.read_text().replace("default cellLimited Gauss linear 1;", grads, 1))
    f = case / "system/controlDict"
    f.write_text(f.read_text().replace("endTime 6000", "endTime 10000"))
    subprocess.run("simpleFoam > log.simpleFoam 2>&1", shell=True, cwd=case)
