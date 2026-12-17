#!/usr/bin/env python3
"""Mesh refinement of the actual case (NACA 2412, Re 2.1e5) with the thickening wake.

    naca2412_mesh_refinement.py <scale 1|1.5> <alpha>        inviscid panel values: CL(0) = 0.258, CL(4) = 0.738
"""
import shutil, sys, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import airfoil_case as d1

s, a = float(sys.argv[1]), int(sys.argv[2])
for n in ("NN", "NF", "NA", "NW"):
    setattr(d1, n, round(getattr(d1, n) * s))
d1.Y1 /= s
d1.YW = 2e-3
case = Path(__file__).resolve().parent / f"cases/n2412_s{s:g}_a{a:02d}"
shutil.rmtree(case, ignore_errors=True)
d1.steady(case, a)
f = case / "system/controlDict"
f.write_text(f.read_text().replace("endTime 2000", "endTime 6000").replace("writeInterval 2000", "writeInterval 6000"))
subprocess.run("blockMesh > log.blockMesh && simpleFoam > log.simpleFoam 2>&1", shell=True, cwd=case)
