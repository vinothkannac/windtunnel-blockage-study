#!/usr/bin/env python3
"""Extract the design metrics of one finished sweep case and write <case>/metrics.json.

    python3 extract.py <case_directory>

Metrics (all on the half model):
  CL, CD, CM            mean of the last 150 SIMPLE iterations (and their standard deviation as a convergence
                        measure).  In the tunnel cases I divide by the EMPTY-tunnel dynamic pressure at the
                        model (measured, see turb_cal.json) rather than by the nominal 50 m/s dynamic pressure,
                        which is the standard way to reference tunnel data.  The uncorrected values are kept as *_raw.
  gamma_up_mean         area-weighted mean of the transition-model intermittency (0 = laminar, 1 = turbulent) in
                        the first cell above the upper wing surface, 15-90 % semi-span.  It measures how much of the
                        wing is laminar.
  sep_frac              upper-surface area with reversed wall shear (separated flow), as a fraction of the area
  tip_lift_share        fraction of the wing lift carried by the outer 30 % of the span (pressure integral)

The wing-surface fields come from foamToVTK (ASCII, wing patch only).  I parse the VTK file myself so that the
extraction needs nothing beyond the Python standard library.
"""
import os, sys, json, glob, math, subprocess
case=os.path.abspath(sys.argv[1]); name=os.path.basename(case)
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","geometry"))
m=float(name[1:]) if name.startswith("m") else 1.0
os.environ["WT_M"]=str(m); os.environ["WT_FREEAIR"]="1" if name=="free" else "0"
from params import *

def coeffs(sub,navg=150):
    f=max(glob.glob(f"{case}/postProcessing/{sub}/*/coefficient*.dat"),key=os.path.getmtime)
    rows=[];hdr=None
    for l in open(f):
        if l.startswith("#"):
            if "Time" in l: hdr=l.lstrip("# ").split()
            continue
        rows.append([float(x) for x in l.split()])
    col={n:i for i,n in enumerate(hdr)}
    last=rows[-navg:]; avg=lambda n: sum(r[col[n]] for r in last)/len(last)
    sd =lambda n: (sum((r[col[n]]-avg(n))**2 for r in last)/len(last))**0.5
    return {"CD":avg("Cd"),"CL":avg("Cl"),"CM":avg("CmPitch"),"CD_sd":sd("Cd"),"CL_sd":sd("Cl"),"iters":int(rows[-1][0])}

def read_vtk(path):
    """ascii XML polydata (.vtp) -> points, polygons (index lists), cell-data dict name->list of tuples"""
    import xml.etree.ElementTree as ET
    root=ET.parse(path).getroot(); piece=root.find(".//Piece")
    arr=lambda el:[float(x) for x in el.text.split()]
    pts_f=arr(piece.find("Points/DataArray")); pts=[tuple(pts_f[i:i+3]) for i in range(0,len(pts_f),3)]
    pl={d.get("Name"):d for d in piece.findall("Polys/DataArray")}
    conn=[int(x) for x in pl["connectivity"].text.split()]; off=[int(x) for x in pl["offsets"].text.split()]
    polys=[]; p0=0
    for o in off: polys.append(conn[p0:o]); p0=o
    cd={}
    for d in piece.findall("CellData/DataArray"):
        v=arr(d); n=int(d.get("NumberOfComponents","1")); cd[d.get("Name")]=[tuple(v[i:i+n]) for i in range(0,len(v),n)]
    return pts,polys,cd

def wing_fields():
    d=f"{case}/VTK"
    if not glob.glob(f"{d}/**/wing*.vtp",recursive=True):
        subprocess.run(f"source /usr/lib/openfoam/openfoam2606/etc/bashrc; cd {case}; foamToVTK -ascii -no-internal -latestTime -patches '(wing)' -fields '(p wallShearStress gammaInt)' > log.foamToVTK 2>&1",shell=True,executable="/bin/bash")
    f=sorted(glob.glob(f"{d}/**/wing*.vtp",recursive=True))[-1]
    return read_vtk(f)

def wing_metrics():
    pts,polys,cd=wing_fields()
    P=cd["p"]; T=cd["wallShearStress"]
    area=[];nrm=[];ctr=[]
    for pl in polys:                         # polygon area vector (Newell)
        a=[0,0,0]
        for j in range(len(pl)):
            p,q=pts[pl[j]],pts[pl[(j+1)%len(pl)]]
            a[0]+=(p[1]-q[1])*(p[2]+q[2]); a[1]+=(p[2]-q[2])*(p[0]+q[0]); a[2]+=(p[0]-q[0])*(p[1]+q[1])
        a=[0.5*x for x in a]; A=math.sqrt(sum(x*x for x in a)) or 1e-30
        area.append(A); nrm.append([x/A for x in a])
        ctr.append([sum(pts[k][c] for k in pl)/len(pl) for c in range(3)])
    # upper-surface faces are the ones whose outward normal points up
    up=[i for i,n in enumerate(nrm) if n[2]>0.3]
    semi=WING_SEMI
    # spanwise lift distribution from the pressure (kinematic p) in 10 strips
    nb=10; lift=[0.0]*nb
    for i,(n,A,c) in enumerate(zip(nrm,area,ctr)):
        b=min(nb-1,int(c[1]/semi*nb)) if 0<=c[1]<semi else None
        if b is not None: lift[b]+=-P[i][0]*n[2]*A
    tot=sum(lift) or 1e-30
    tip_share=sum(lift[7:])/tot
    # separated fraction of the upper surface: streamwise wall shear opposite in sign to the attached majority
    sx=[T[i][0] for i in up]; s=sorted(sx); med=s[len(s)//2]; sign=1 if med>=0 else -1
    A_up=sum(area[i] for i in up); A_sep=sum(area[i] for i in up if sign*T[i][0]<0)
    sep_frac=A_sep/A_up
    # outboard separated fraction (eta>0.6)
    ob=[i for i in up if ctr[i][1]>0.6*semi]; sep_out=sum(area[i] for i in ob if sign*T[i][0]<0)/max(1e-30,sum(area[i] for i in ob))
    # transition location at eta=0.5 : steepest rise of |tau| on the upper surface after the laminar region
    G=cd.get("gammaInt")
    def xtr(eta):
        # onset of transition = first x/c (from LE, x/c>0.02) where the LM intermittency gammaInt (wall-adjacent cell) exceeds 0.5
        if G is None: return None
        c0=wing_chord(eta*semi); xle=WING_X_ROOT+eta*semi*math.tan(WING_SWEEP_LE*math.pi/180)
        S=sorted(((ctr[i][0]-(xle+PIVOT_X-PIVOT_BODY_X))/c0,G[i] if not isinstance(G[i],(list,tuple)) else G[i][0]) for i in up if abs(ctr[i][1]-eta*semi)<0.04*semi)
        S=[(x,g) for x,g in S if 0.02<x<0.98]
        if len(S)<12: return None
        k=2; xs=[x for x,_ in S]; gs=[g for _,g in S]
        sm=[sum(gs[max(0,j-k):j+k+1])/len(gs[max(0,j-k):j+k+1]) for j in range(len(gs))]
        for j in range(len(sm)):
            if sm[j]>0.5: return xs[j]
        return 1.0   # no transition before TE
    gv=lambda i:(G[i][0] if isinstance(G[i],(list,tuple)) else G[i])
    mid=[i for i in up if 0.15*semi<ctr[i][1]<0.9*semi]
    gam_mean=(sum(gv(i)*area[i] for i in mid)/sum(area[i] for i in mid)) if (G is not None and mid) else None
    return {"gamma_up_mean":gam_mean,"tip_lift_share":tip_share,"sep_frac":sep_frac,"sep_frac_outboard":sep_out,
            "xtr_c_eta50":xtr(0.5),"xtr_c_eta75":xtr(0.75),"lift_strips":[l/tot for l in lift]}

res={"name":name,"m":m,"free":name=="free","U_TS":U_TS,"span_over_width":2*WING_SEMI/W_TS if name!="free" else 0,
     "blockage_pct":None}
res.update(coeffs("coeffsAll")); res["wing"]=coeffs("coeffsWing")
# normalise tunnel coefficients by the EMPTY-tunnel dynamic pressure at the model (measured, turb_cal.json), keep raw values
try:
    _r=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"turb_cal.json")))["U_emp_ratio"]**2 if name!="free" else 1.0
except Exception: _r=1.0
res["q_ratio_empty"]=_r
for _k in ("CD","CL","CM"): res[_k+"_raw"]=res[_k]; res[_k]=res[_k]/_r
try: res.update(wing_metrics())
except Exception as e: res["wing_error"]=repr(e)
json.dump(res,open(f"{case}/metrics.json","w"),indent=1); print(json.dumps({k:v for k,v in res.items() if k!="lift_strips"},indent=1))
