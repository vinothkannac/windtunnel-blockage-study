#!/usr/bin/env python3
"""2D NACA 2412 C-grid case: steady (simpleFoam) or ramped inflow angle (pimpleFoam), k-omega SST.

    airfoil_case.py <dir> steady <alpha_deg>
    airfoil_case.py <dir> ramp   <reduced_rate k> <steady_case_to_start_from>

Chord and Re match the base study (mean aerodynamic chord, 50 m/s).  Far field ("open air") at 30 chords.
"""
import math, os, shutil, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "geometry"))
os.environ["WT_M"] = "1.0"
from params import CBAR as C, NU

U = 50.0
R = 30 * C                      # far-field radius, centred on the trailing edge
SPAN = 0.1 * C
Y1 = 1.0e-5                     # first cell height [m], y+ about 1
YW = None                       # first cell at the outlet end of the wake (None = Y1)
NN, NF, NA, NW = 100, 60, 90, 90
K_IN, OM_IN = 0.034, 84.0       # base-study freestream turbulence at the model
A0, A1 = 0.0, 16.0              # ramp limits [deg]
CONV = C / U                    # convective time [s]
DT = float(os.environ.get("RAMP_DT", "4e-6"))   # fixed ramp time step [s]

def surface(x, side):
    """NACA 2412 surface point (chord = 1), sharp trailing edge; side = +1 upper, -1 lower."""
    m, p, t = 0.02, 0.4, 0.12
    yt = 5 * t * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    if x < p:
        yc, dy = m / p**2 * (2 * p * x - x * x), 2 * m / p**2 * (p - x)
    else:
        yc, dy = m / (1 - p)**2 * (1 - 2 * p + 2 * p * x - x * x), 2 * m / (1 - p)**2 * (p - x)
    th = math.atan(dy)
    return (x - side * yt * math.sin(th)) * C, (yc + side * yt * math.cos(th)) * C

def ratio(first, length, n):
    """Last/first cell ratio of a geometric distribution with the given first cell."""
    lo, hi = 1.000001, 2.0
    for _ in range(100):
        r = 0.5 * (lo + hi)
        lo, hi = (r, hi) if first * (r**n - 1) / (r - 1) < length else (lo, r)
    return r**(n - 1)

def block_mesh():
    xs, xo = 0.3, C + R
    def far(deg, side):   # deg measured from the upstream direction
        a = math.radians(deg)
        return C - R * math.cos(a), side * R * math.sin(a)
    # 2D points: 0 TE, 1 LE
    P = [(C, 0), (0, 0), surface(xs, 1), surface(xs, -1), far(0, 1), far(80, 1), far(90, 1),
         far(80, -1), far(90, -1), (xo, 0), (xo, R), (xo, -R)]
    n = len(P)
    pt = lambda p, z: f"({p[0]:.9g} {p[1]:.9g} {z:.9g})"
    verts = "\n".join(pt(p, z) for z in (0, SPAN) for p in P)
    g = ratio(Y1, R, NN)
    nose, aft = 0.15, "((0.5 0.5 4) (0.5 0.5 0.25))"
    # corners (inner start, inner end, outer end, outer start), counter-clockwise in x-y
    blocks = [  # corners, streamwise cells, streamwise grading
        ((2, 0, 6, 5), NA, aft), ((1, 2, 5, 4), NF, f"{1/nose:.6g}"),
        ((3, 1, 4, 7), NF, f"{nose}"), ((0, 3, 7, 8), NA, aft),
        ((9, 0, 8, 11), NW, f"{1/60:.6g}"), ((0, 9, 10, 6), NW, "60"),
    ]
    out = []
    for (a, b, c, d), ns, gs in blocks:
        ids = [a, b, c, d] + [a + n, b + n, c + n, d + n]
        gw = g if YW is None else ratio(YW, R, NN)          # vertex 9 = wake line at the outlet
        g0, g1 = (gw if a == 9 else g), (gw if b == 9 else g)
        out.append(f"hex ({' '.join(map(str, ids))}) ({ns} {NN} 1) "
                   f"edgeGrading ({gs} {gs} {gs} {gs} {g0:.6g} {g1:.6g} {g1:.6g} {g0:.6g} 1 1 1 1)")
    def stations(a, b, m=80):
        return [a + (b - a) * 0.5 * (1 - math.cos(math.pi * i / m)) for i in range(1, m)]
    edges = []
    for z, o in ((0, 0), (SPAN, n)):
        for a, b, x0, x1, s in ((0, 2, 1, xs, 1), (2, 1, xs, 0, 1), (1, 3, 0, xs, -1), (3, 0, xs, 1, -1)):
            pts = " ".join(pt(surface(x, s), z) for x in stations(x0, x1))
            edges.append(f"polyLine {a+o} {b+o} ({pts})")
        for a, b, d, s in ((6, 5, 85, 1), (5, 4, 40, 1), (4, 7, 40, -1), (7, 8, 85, -1)):
            edges.append(f"arc {a+o} {b+o} {pt(far(d, s), z)}")
    def face(a, b):
        return f"({a} {b} {b+n} {a+n})"
    patches = {
        "airfoil": ("wall", [face(0, 2), face(2, 1), face(1, 3), face(3, 0)]),
        "farfield": ("patch", [face(6, 5), face(5, 4), face(4, 7), face(7, 8), face(10, 6), face(8, 11)]),
        "outlet": ("patch", [face(9, 10), face(11, 9)]),
    }
    bnd = "\n".join(f"{k} {{ type {t}; faces ({' '.join(f)}); }}" for k, (t, f) in patches.items())
    return (f"scale 1;\nvertices (\n{verts}\n);\nblocks (\n" + "\n".join(out) + "\n);\nedges (\n"
            + "\n".join(edges) + f"\n);\nboundary (\n{bnd}\n);\n")

def alpha_of(t, rate, t0, ta):
    """Angle [deg] at time t: hold A0 until t0, rate rises linearly over ta, constant, falls over ta."""
    T = (A1 - A0) / rate + ta
    s = min(max(t - t0, 0.0), T)
    if s < ta:
        d = 0.5 * rate * s * s / ta
    elif s < T - ta:
        d = rate * (s - 0.5 * ta)
    else:
        d = (A1 - A0) - 0.5 * rate * (T - s)**2 / ta
    return A0 + d

def vel(alpha):
    a = math.radians(alpha)
    return f"({U*math.cos(a):.8g} {U*math.sin(a):.8g} 0)"

def write(case, name, body, cls="dictionary"):
    p = case / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(f"FoamFile {{ version 2.0; format ascii; class {cls}; object {p.name}; }}\n{body}")

def fields(case, alpha, u_far):
    def f(name, cls, dims, internal, far, out, wall):
        write(case, f"0/{name}", f"dimensions {dims};\ninternalField uniform {internal};\nboundaryField\n{{\n"
              f"airfoil {{ {wall} }}\nfarfield {{ {far} }}\noutlet {{ {out} }}\n"
              "frontAndBack { type empty; }\ndefaultFaces { type empty; }\n}\n", cls)
    zg = "type zeroGradient;"
    fix = lambda v: f"type fixedValue; value uniform {v};"
    io = lambda v: f"type inletOutlet; inletValue uniform {v}; value uniform {v};"
    f("U", "volVectorField", "[0 1 -1 0 0 0 0]", vel(alpha), u_far, io("(0 0 0)"), "type noSlip;")
    f("p", "volScalarField", "[0 2 -2 0 0 0 0]", 0, zg, fix(0), zg)
    f("k", "volScalarField", "[0 2 -2 0 0 0 0]", K_IN, fix(K_IN), io(K_IN), fix(1e-10))
    f("omega", "volScalarField", "[0 0 -1 0 0 0 0]", OM_IN, fix(OM_IN), io(OM_IN), f"type omegaWallFunction; value uniform {OM_IN};")
    f("nut", "volScalarField", "[0 2 -1 0 0 0 0]", 0, "type calculated; value uniform 0;",
      "type calculated; value uniform 0;", "type nutLowReWallFunction; value uniform 0;")

def common(case):
    write(case, "system/blockMeshDict", block_mesh())
    write(case, "constant/transportProperties", f"transportModel Newtonian;\nnu {NU};\n")
    write(case, "constant/turbulenceProperties", "simulationType RAS;\nRAS { model kOmegaSST; turbulence on; printCoeffs off; }\n")

def control(app, end, dt, extra):
    # forces are written in mesh axes (x, y); postprocess.py rotates them into lift and drag
    return (f"application {app}; startFrom startTime; startTime 0; stopAt endTime; endTime {end:.8g}; deltaT {dt:.8g};\n"
            f"{extra}\nwriteFormat binary; writePrecision 10; timeFormat general; timePrecision 10; runTimeModifiable false;\n"
            "functions { coeffs { type forceCoeffs; libs (forces); writeControl timeStep; writeInterval 1; patches (airfoil);\n"
            "  rho rhoInf; rhoInf 1; liftDir (0 1 0); dragDir (1 0 0); pitchAxis (0 0 -1);\n"
            f"  CofR ({0.25*C:.8g} 0 0); lRef {C:.8g}; Aref {C*SPAN:.8g}; magUInf {U}; }} }}\n")

def schemes(case, ddt, bounded):
    write(case, "system/fvSchemes", f"""ddtSchemes {{ default {ddt}; }}
gradSchemes {{ default cellLimited Gauss linear 1; }}
divSchemes {{ default none; div(phi,U) {bounded}Gauss linearUpwind grad(U);
  "div\\(phi,(k|omega)\\)" {bounded}Gauss limitedLinear 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }}
laplacianSchemes {{ default Gauss linear limited corrected 0.5; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default limited corrected 0.5; }}
wallDist {{ method meshWave; }}
""")

def steady(case, alpha):
    common(case)
    fields(case, alpha, f"type fixedValue; value uniform {vel(alpha)};")
    write(case, "system/controlDict", control("simpleFoam", 2000, 1, "writeControl timeStep; writeInterval 2000; purgeWrite 1;"))
    schemes(case, "steadyState", "bounded ")
    write(case, "system/fvSolution", """solvers {
  p { solver GAMG; smoother DICGaussSeidel; tolerance 1e-9; relTol 0.05; }
  Phi { $p; }
  "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0.1; } }
SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; }
potentialFlow { nNonOrthogonalCorrectors 5; }
relaxationFactors { equations { U 0.8; ".*" 0.6; } }
""")

def ramp(case, k, start):
    common(case)
    rate = math.degrees(2 * k * U / C)                    # deg/s
    t0, ta = 2 * CONV, 2 * CONV
    end = t0 + (A1 - A0) / rate + ta + 10 * CONV
    n = 2000
    table = " ".join(f"({end*i/n:.9g} {vel(alpha_of(end*i/n, rate, t0, ta))})" for i in range(n + 1))
    fields(case, A0, f"type uniformFixedValue; uniformValue table ({table}); value uniform {vel(A0)};")
    latest = max((d for d in start.iterdir() if d.name.isdigit() and d.name != "0"), key=lambda d: int(d.name))
    for f in ("U", "p", "k", "omega", "nut"):             # steady interior solution, ramp boundary conditions
        old, new = (latest / f).read_bytes(), case / "0" / f
        text = new.read_bytes()
        i, j = old.index(b"internalField"), old.index(b"boundaryField")
        head = old[:old.index(b"dimensions")]
        new.write_bytes(head + text[text.index(b"dimensions"):text.index(b"internalField")] + old[i:j]
                        + text[text.index(b"boundaryField"):])
    shutil.copy(latest / "phi", case / "0" / "phi")        # consistent face fluxes, avoids a restart transient
    write(case, "system/controlDict", control("pimpleFoam", end, DT,
          f"adjustTimeStep no;\nwriteControl adjustableRunTime; writeInterval {end/8:.10g};"))
    schemes(case, "backward", "")
    write(case, "system/fvSolution", """solvers {
  p { solver GAMG; smoother DICGaussSeidel; tolerance 1e-8; relTol 0.05; }
  pFinal { $p; relTol 0; }
  "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; }
  "(U|k|omega)Final" { $U; relTol 0; } }
PIMPLE { nOuterCorrectors 1; nCorrectors 4; nNonOrthogonalCorrectors 2; }
relaxationFactors { equations { ".*" 1; } }
""")
    # A uniform body force dV_inf/dt turns the whole freestream together with the far-field boundary value.
    write(case, "constant/fvOptions", f"""gust
{{
    type vectorCodedSource; name gust; selectionMode all; fields (U);
    codeInclude #{{ #include "mathematicalConstants.H" #}};
    codeCorrect #{{ #}};
    codeConstrain #{{ #}};
    codeAddSup
    #{{
        const scalar rate = {rate:.12g}, t0 = {t0:.12g}, ta = {ta:.12g}, A0 = {A0}, A1 = {A1}, U = {U};
        auto vinf = [&](const scalar t)
        {{
            const scalar T = (A1 - A0)/rate + ta;
            const scalar s = min(max(t - t0, scalar(0)), T);
            scalar d;
            if (s < ta) d = 0.5*rate*s*s/ta;
            else if (s < T - ta) d = rate*(s - 0.5*ta);
            else d = (A1 - A0) - 0.5*rate*sqr(T - s)/ta;
            const scalar a = (A0 + d)*constant::mathematical::pi/180;
            return vector(U*cos(a), U*sin(a), 0);
        }};
        const scalar t = mesh_.time().value(), dt = mesh_.time().deltaTValue();
        const vector acc = (vinf(t) - vinf(t - dt))/dt;
        const scalarField& V = mesh_.V();
        vectorField& Su = eqn.source();
        forAll(V, i) Su[i] -= V[i]*acc;
    #}};
}}
""")
    (case / "ramp.txt").write_text(f"{k} {rate} {t0} {ta}\n")

if __name__ == "__main__":
    case, mode = Path(sys.argv[1]).resolve(), sys.argv[2]
    shutil.rmtree(case, ignore_errors=True)
    if mode == "steady":
        steady(case, float(sys.argv[3]))
    else:
        ramp(case, float(sys.argv[3]), Path(sys.argv[4]).resolve())
