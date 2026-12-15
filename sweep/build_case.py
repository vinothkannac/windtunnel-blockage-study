#!/usr/bin/env python3
"""Build one complete OpenFOAM case of the blockage sweep.

    python3 build_case.py <outdir> <model_scale m> [freeair]

The model is scaled by m and the test-section speed is set to 50/m, so the chord Reynolds number is the
same (2.1e5) in every case and the only thing that changes is the blockage.  "freeair" replaces the
tunnel by a 2.4 m x 2.4 m duct with slip walls, which is my free-air reference (blockage ~0.1 %).

Modelling choices (the reasoning is in the README, "Numerical setup"):
  * k-omega SST with the Langtry-Menter gamma-ReTheta transition model (kOmegaSSTLM).  At Re_c ~ 2e5 a large
    part of the wing is laminar, so a fully turbulent model would hide any effect of blockage on transition.
  * Wall-resolved boundary layers on the model (y+ ~ 1-3), because the transition model needs them.
  * The background cell size scales with m, so every case has the same number of cells per chord.  An earlier
    sweep with a fixed cell size mixed mesh resolution into the blockage effect (CD changed by up to 18 %).
"""
import os, sys, subprocess, json, math
out=os.path.abspath(sys.argv[1]); m=float(sys.argv[2]); free=len(sys.argv)>3 and sys.argv[3]=="freeair"
os.environ["WT_M"]=str(m); os.environ["WT_FREEAIR"]="1" if free else "0"
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(here,"..","geometry"))
from params import *
NP=int(os.environ.get("WT_NP","5"))
for d in ("0/include","constant/triSurface","system"): os.makedirs(f"{out}/{d}",exist_ok=True)
subprocess.run([sys.executable,os.path.join(here,"..","geometry","make_geometry.py"),f"{out}/constant/triSurface"],check=True,stdout=subprocess.DEVNULL,env=os.environ)
W=lambda f,s: open(f"{out}/{f}","w").write(s)
HDR='FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'

# ------------------------------------------------ turbulence / inlet
# k and omega at the model nose station, MEASURED in an empty-tunnel run (make_empty.py).  The free-air case
# must reproduce this freestream turbulence at the model, otherwise transition differs for the wrong reason.
cal=os.path.join(here,"turb_cal.json")
k_in=1.5*(TU_IN*U_IN)**2; om_in=k_in/(NUT_RATIO*NU)
if free:
    c=json.load(open(cal)) if os.path.exists(cal) else {"k":1.5*(0.004*U_TS)**2,"omega":100.0*U_TS/50.0}
    # Freestream decay of the SST equations: omega(t) = om0/(1 + beta om0 t), k ~ (1 + beta om0 t)^(-beta*/beta).
    # I invert this to find the inlet values that give the measured k and omega at the nose station.
    t=(PIVOT_X-PIVOT_BODY_X)/U_TS; b,bs=0.0828,0.09   # free-stream SST constants (beta2, beta*)
    om_in=c["omega"]/(1-b*c["omega"]*t); k_in=c["k"]*(1+b*om_in*t)**(bs/b)
Tu_pct=100*math.sqrt(2/3*k_in)/U_IN         # turbulence intensity at the inlet; seeds the ReThetat inlet value below
ReT=(1173.51-589.428*Tu_pct+0.2196/Tu_pct**2) if Tu_pct<=1.3 else 331.5*(Tu_pct-0.5658)**-0.671
W("0/include/initialConditions",f"""flowVelocity ({U_IN:.6f} 0 0);
pressure 0;
turbulentKE {k_in:.6e};
turbulentOmega {om_in:.6e};
ReThetaInlet {ReT:.4f};
""")

# ------------------------------------------------ mesh
DX=0.05*m   # background cell scales with model -> constant cells per chord at every m
# Background mesh: half domain (symmetry plane at y = 0).  Cell size DX scales with m so that the model is always
# resolved by the same number of cells; the block is offset so no wall lies on a grid plane.
ymax=W_SET/2+0.06; ny=round(ymax/DX); zlo=-H_SET/2-0.025; nz=round((H_SET+0.1)/DX); nx=round(4.6/DX)
x0=PIVOT_X-PIVOT_BODY_X
vs=[(-0.07,0,zlo),(4.53,0,zlo),(4.53,ymax,zlo),(-0.07,ymax,zlo),(-0.07,0,zlo+nz*DX),(4.53,0,zlo+nz*DX),(4.53,ymax,zlo+nz*DX),(-0.07,ymax,zlo+nz*DX)]
W("system/blockMeshDict",HDR%"blockMeshDict"+"scale 1;\nvertices (%s);\nblocks (hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1));\nedges ();\nboundary\n(\n symm { type symmetryPlane; faces ((0 1 5 4)); }\n bgOuter { type wall; faces ((0 4 7 3) (1 2 6 5) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n);\n"%(" ".join("(%.6g %.6g %.6g)"%p for p in vs),nx,ny,nz))
W("system/surfaceFeatureExtractDict",HDR%"surfaceFeatureExtractDict"+'model.stl { extractionMethod extractFromSurface; includedAngle 150; subsetFeatures { nonManifoldEdges no; openEdges yes; } writeObj no; }\n')
# Surface refinement level 6 on the model gives ~0.8 mm cells at m = 1 (about 80 cells along the mean chord).
# Six prism layers with expansion ratio 1.4 reach a y+ of about 1-3; thicker stacks collapsed on the thin
# trailing edges and the tail, and finer first layers failed to extrude (coverage 7-50 %), so this is the
# thinnest set-up I found that still gives 80-90 % layer coverage on the model.
lvl=int(os.environ.get("WT_LVL","6"))
# First prism-layer height 3e-5 m at m = 1 gives y+ of about 1-3 on the wing; it scales with m because the
# friction velocity scales with the test-section speed, which is 50/m.
y1=float(os.environ.get("WT_Y1","3e-5"))*m
boxes=f"""    boxTS    {{ type searchableBox; min ({X_TS0-0.2} -1 -0.25); max ({X_TS1+0.4} 0.30 0.25); }}
    boxModel {{ type searchableBox; min ({x0-0.10*m} -1 {-0.10*m}); max ({x0+0.80*m} {0.23*m} {0.12*m}); }}
"""+("" if free else "    boxTunnel { type searchableBox; min (-0.1 -1 -1); max (%g 1 1); }\n"%(X_OUT+0.1))
shells="        boxTS { mode inside; levels ((1E15 2)); }\n        boxModel { mode inside; levels ((1E15 3)); }\n"+("" if free else "        boxTunnel { mode inside; levels ((1E15 1)); }\n")
wl=(1,1) if free else (2,2)      # tunnel-wall refinement level; walls use wall functions (they are not the object of study)
wlayers="" if free else "        walls { nSurfaceLayers 3; firstLayerThickness 5e-4; expansionRatio 1.3; minThickness 1e-4; }\n"
W("system/snappyHexMeshDict",HDR%"snappyHexMeshDict"+f"""
castellatedMesh true; snap true; addLayers true;
geometry
{{
    tunnel.stl {{ type triSurfaceMesh; name tunnel; regions {{ inlet {{name inlet;}} outlet {{name outlet;}} walls {{name walls;}} }} }}
    model.stl  {{ type triSurfaceMesh; name model; regions {{ fuselage {{name fuselage;}} wing {{name wing;}} htail {{name htail;}} vtail {{name vtail;}} sting {{name sting;}} }} }}
{boxes}}}
castellatedMeshControls
{{
    maxLocalCells 4000000; maxGlobalCells 6000000; minRefinementCells 20; maxLoadUnbalance 0.2;
    nCellsBetweenLevels 3; resolveFeatureAngle 30; allowFreeStandingZoneFaces true;
    features ( {{ file "model.eMesh"; level {lvl}; }} );
    refinementSurfaces
    {{
        tunnel {{ level ({wl[0]} {wl[1]}); regions {{ inlet {{ level (1 1); patchInfo {{ type patch; }} }} outlet {{ level (1 1); patchInfo {{ type patch; }} }} walls {{ level ({wl[0]} {wl[1]}); patchInfo {{ type wall; }} }} }} }}
        model  {{ level ({lvl} {lvl}); patchInfo {{ type wall; }} regions {{ sting {{ level (4 4); }} }} }}
    }}
    refinementRegions
    {{
{shells}    }}
    locationInMesh (0.25 0.12 0.10);
}}
snapControls {{ nSmoothPatch 3; tolerance 2.0; nSolveIter 60; nRelaxIter 5; nFeatureSnapIter 10; implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false; }}
addLayersControls
{{
    relativeSizes false; expansionRatio 1.3; firstLayerThickness 1e-4; minThickness 1e-6;
    layers
    {{
        "(fuselage|wing|htail|vtail)" {{ nSurfaceLayers {os.environ.get("WT_NL","6")}; firstLayerThickness {y1:.3e}; expansionRatio {os.environ.get("WT_ER","1.4")}; minThickness {y1*0.1:.2e}; }}
        sting {{ nSurfaceLayers 3; firstLayerThickness 2e-4; expansionRatio 1.3; minThickness 5e-5; }}
{wlayers}    }}
    nGrow 0; featureAngle 150; slipFeatureAngle 30; nRelaxIter 5; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.6; maxThicknessToMedialRatio 0.45; minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 60; nRelaxedIter 40;
}}
meshQualityControls
{{
    maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-15; minTetQuality 1e-15; minArea -1;
    minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75;
    relaxed {{ maxNonOrtho 75; }}
}}
mergeTolerance 1e-6; debug 0;
""")

# ------------------------------------------------ solver setup
W("system/controlDict",HDR%"controlDict"+f"""
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {os.environ.get('WT_ITERS','1500')}; deltaT 1;
writeControl timeStep; writeInterval 250; purgeWrite 1; writeFormat binary; writePrecision 8; timeFormat general; timePrecision 6; runTimeModifiable true;
functions
{{
    coeffsAll
    {{ type forceCoeffs; libs (forces); writeControl timeStep; writeInterval 1; patches (fuselage wing htail vtail);
       rho rhoInf; rhoInf 1; liftDir (0 0 1); dragDir (1 0 0); pitchAxis (0 -1 0);
       CofR ({PIVOT_X:.5f} 0 {PIVOT_Z}); lRef {CBAR:.6f}; Aref {S_HALF:.7f}; magUInf {U_TS:.5f}; }}
    coeffsWing
    {{ type forceCoeffs; libs (forces); writeControl timeStep; writeInterval 1; patches (wing);
       rho rhoInf; rhoInf 1; liftDir (0 0 1); dragDir (1 0 0); pitchAxis (0 -1 0);
       CofR ({PIVOT_X:.5f} 0 {PIVOT_Z}); lRef {CBAR:.6f}; Aref {S_HALF:.7f}; magUInf {U_TS:.5f}; }}
    yPlus {{ type yPlus; libs (fieldFunctionObjects); writeFields yes; writeControl writeTime; }}
    wallShearStress {{ type wallShearStress; libs (fieldFunctionObjects); writeControl writeTime; patches (wing fuselage); }}
}}
""")
W("system/fvSchemes",HDR%"fvSchemes"+"""ddtSchemes { default steadyState; }
gradSchemes { default cellLimited Gauss linear 1; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U);
  "div\\(phi,(k|omega|ReThetat|gammaInt)\\)" bounded Gauss limitedLinear 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
""")
W("system/fvSolution",HDR%"fvSolution"+"""solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05; }
    "(U|k|omega|ReThetat|gammaInt)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0.1; }
}
SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; residualControl { p 1e-6; U 1e-7; "(k|omega|ReThetat|gammaInt)" 1e-6; } }
relaxationFactors { equations { U 0.8; ".*" 0.8; } }
""")
W("system/decomposeParDict",HDR%"decomposeParDict"+f"numberOfSubdomains {NP};\nmethod scotch;\n")
W("constant/transportProperties",HDR%"transportProperties"+"transportModel Newtonian;\nnu 1.5e-05;\n")
W("constant/turbulenceProperties",HDR%"turbulenceProperties"+"simulationType RAS;\nRAS { model kOmegaSSTLM; turbulence on; printCoeffs on; }\n")

def field(name,dims,cls,internal,bc):
    W(f"0/{name}",f'FoamFile {{ version 2.0; format ascii; class {cls}; object {name}; }}\n#include "include/initialConditions"\ndimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n{bc}}}\n')
MODEL='"(fuselage|wing|htail|vtail|sting)"'
wallU="slip" if free else "noSlip"
def bc(inlet,outlet,wall,model,symm="symmetryPlane"):
    return f"    inlet {{ {inlet} }}\n    outlet {{ {outlet} }}\n    walls {{ {wall} }}\n    {MODEL} {{ {model} }}\n    symm {{ type {symm}; }}\n"
zg="type zeroGradient;"
field("U","[0 1 -1 0 0 0 0]","volVectorField","uniform $flowVelocity",bc("type fixedValue; value uniform $flowVelocity;","type inletOutlet; inletValue uniform (0 0 0); value uniform $flowVelocity;",f"type {wallU};","type noSlip;"))
field("p","[0 2 -2 0 0 0 0]","volScalarField","uniform $pressure",bc(zg,"type fixedValue; value uniform $pressure;",zg,zg))
kw=zg if free else "type kqRWallFunction; value uniform $turbulentKE;"
field("k","[0 2 -2 0 0 0 0]","volScalarField","uniform $turbulentKE",bc("type fixedValue; value uniform $turbulentKE;","type inletOutlet; inletValue uniform $turbulentKE; value uniform $turbulentKE;",kw,"type kqRWallFunction; value uniform $turbulentKE;"))
ow=zg if free else "type omegaWallFunction; value uniform $turbulentOmega;"
field("omega","[0 0 -1 0 0 0 0]","volScalarField","uniform $turbulentOmega",bc("type fixedValue; value uniform $turbulentOmega;","type inletOutlet; inletValue uniform $turbulentOmega; value uniform $turbulentOmega;",ow,"type omegaWallFunction; value uniform $turbulentOmega;"))
nw="type calculated; value uniform 0;" if free else "type nutkWallFunction; value uniform 0;"
field("nut","[0 2 -1 0 0 0 0]","volScalarField","uniform 0",bc("type calculated; value uniform 0;","type calculated; value uniform 0;",nw,"type nutUSpaldingWallFunction; value uniform 0;"))
field("ReThetat","[0 0 0 0 0 0 0]","volScalarField","uniform $ReThetaInlet",bc("type fixedValue; value uniform $ReThetaInlet;","type inletOutlet; inletValue uniform $ReThetaInlet; value uniform $ReThetaInlet;",zg,zg))
field("gammaInt","[0 0 0 0 0 0 0]","volScalarField","uniform 1",bc("type fixedValue; value uniform 1;","type inletOutlet; inletValue uniform 1; value uniform 1;",zg,zg))

# ------------------------------------------------ per-case run script
W("run.sh",f"""#!/bin/bash
cd "${{0%/*}}" || exit 1
source /usr/lib/openfoam/openfoam2606/etc/bashrc 2>/dev/null
export OMP_NUM_THREADS=1
step=${{1:-all}}
if [[ $step == mesh || $step == all ]]; then
    rm -rf constant/polyMesh constant/extendedFeatureEdgeMesh
    blockMesh > log.blockMesh && surfaceFeatureExtract > log.surfaceFeatures && snappyHexMesh -overwrite > log.snappy && checkMesh > log.checkMesh
fi
if [[ $step == solve || $step == all ]]; then
    rm -rf processor* log.decompose log.simpleFoam
    decomposePar -force > log.decompose
    mpirun -np {NP} simpleFoam -parallel > log.simpleFoam 2>&1
    reconstructPar -latestTime -fields '(U p k omega nut gammaInt ReThetat yPlus wallShearStress)' > log.reconstruct 2>&1
fi
""")
os.chmod(f"{out}/run.sh",0o755)
print(f"{out}: m={m} free={free} U_TS={U_TS:.2f} U_IN={U_IN:.3f} Re_c={RE_C:.3g} span/W={2*WING_SEMI/W_TS:.3f} y1={y1:.2e} Tu_seed={Tu_pct:.2f}% ReThetat={ReT:.0f}")
