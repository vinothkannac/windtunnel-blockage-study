#!/usr/bin/env python3
"""Build an EMPTY tunnel (or empty free-air duct) case at m = 1 for calibration.

    python3 make_empty.py <outdir> [freeair]

The empty-tunnel run answers two questions that the model runs cannot:
  1. What turbulence (k, omega) and what speed does the model actually see at its station?  The contraction
     amplifies the inlet turbulence, so the value at the model is not the inlet value, and I need it to set up
     the free-air reference consistently.
  2. How far is the empty-tunnel speed from the nominal one?  Tunnel coefficients are referenced to that speed.
I probe U, k, omega and p along the centreline from the settling chamber to behind the model station.
The empty free-air duct is used afterwards to check that my free-air inlet values reproduce the same k and
omega at the model nose.  It is built from the same builder as the sweep cases, with the model removed.
"""
import os, sys, re, subprocess, json
out=os.path.abspath(sys.argv[1]); free="freeair" in sys.argv
here=os.path.dirname(os.path.abspath(__file__))
args=[sys.executable,os.path.join(here,"build_case.py"),out,"1.0"]+(["freeair"] if free else [])
subprocess.run(args,check=True,stdout=subprocess.DEVNULL)
sd=f"{out}/system/snappyHexMeshDict"; s=open(sd).read()
s="\n".join(l for l in s.split("\n") if not l.strip().startswith(("model.stl","features","model  {")))
s=re.sub(r'\n\s*"\(fuselage\|wing\|htail\|vtail\)"[^\n]*','',s); s=re.sub(r'\n\s*sting \{ nSurfaceLayers[^\n]*','',s)
s=s.replace("allowFreeStandingZoneFaces true;","allowFreeStandingZoneFaces true; features ();")
if free: s=s.replace("addLayers true","addLayers false")
open(sd,"w").write(s)
os.environ["WT_FREEAIR"]="1" if free else "0"; os.environ["WT_M"]="1.0"
sys.path.insert(0,os.path.join(here,"..","geometry")); from params import PIVOT_X,PIVOT_BODY_X,X_TS0
xs=[0.20,0.60,1.00,X_TS0-0.1,X_TS0,PIVOT_X-PIVOT_BODY_X-0.05,PIVOT_X-PIVOT_BODY_X,PIVOT_X-0.1,PIVOT_X,PIVOT_X+0.15,PIVOT_X+0.3]
pl=" ".join(f"({x:.4f} 0.0 0.0)" for x in xs)
cd=f"{out}/system/controlDict"; t=open(cd).read(); i=t.index("functions")
t=t[:i]+f"""functions
{{
    cl {{ type probes; libs (sampling); writeControl timeStep; writeInterval 20; fields (p U k omega nut); probeLocations ({pl}); }}
}}
"""
t=re.sub(r"endTime \d+;","endTime 600;",t); open(cd,"w").write(t)
rs=f"{out}/run.sh"; r=open(rs).read()
r=r.replace("blockMesh > log.blockMesh && surfaceFeatureExtract > log.surfaceFeatures && snappyHexMesh","blockMesh > log.blockMesh && snappyHexMesh")
open(rs,"w").write(r); print("probes at x =",[round(x,3) for x in xs])
