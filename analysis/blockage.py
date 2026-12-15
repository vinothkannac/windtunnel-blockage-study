#!/usr/bin/env python3
"""Design checks for the model-scale wind tunnel: blockage, Reynolds and Mach number, boundary-layer
growth against the wall divergence, and first-order closed-test-section wall corrections.

    python3 blockage.py [CD0]        CD0 = zero-lift drag coefficient used for wake blockage (default 0.0376, the baseline CFD value)

The model frontal area and volume come from ray casting the STL along the flow direction on a 0.5 mm grid.
I did this instead of projecting the mesh because it gives the true silhouette (overlap between wing and
fuselage counted once) with no dependency beyond the standard library.

The correction formulas are textbook first-order estimates (Pope/Barlow/Rae solid and wake blockage,
Pope's lift-interference chart value).  I use them only as a screening check on the design.  They are not
a substitute for the CFD comparison of in-tunnel and free-air results, which is the actual study.
Writes results/blockage_m1.json.
"""
import math, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "geometry"))
from params import *

def read_stl(path):
    solids, cur = {}, None
    for line in open(path):
        w = line.split()
        if not w: continue
        if w[0] == "solid": cur = solids.setdefault(w[1], []); v = []
        elif w[0] == "vertex":
            v.append(tuple(map(float, w[1:4])))
            if len(v) == 3: cur.append(tuple(v)); v = []
    return solids

def raycast(tris, h=0.0005):
    """-> (frontal area [m2], union volume [m3], y,z extents) by casting rays along +x."""
    ys=[p[1] for t in tris for p in t]; zs=[p[2] for t in tris for p in t]
    y0,y1,z0,z1=min(ys),max(ys),min(zs),max(zs)
    cross={}
    for a,b,c in tris:
        u=(b[0]-a[0],b[1]-a[1],b[2]-a[2]); w=(c[0]-a[0],c[1]-a[1],c[2]-a[2])
        nx=u[1]*w[2]-u[2]*w[1]
        if abs(nx)<1e-18: continue
        bb=(min(a[1],b[1],c[1]),max(a[1],b[1],c[1]),min(a[2],b[2],c[2]),max(a[2],b[2],c[2]))
        i0,i1=int((bb[0]-y0)/h),int((bb[1]-y0)/h)+1; j0,j1=int((bb[2]-z0)/h),int((bb[3]-z0)/h)+1
        det=(b[1]-a[1])*(c[2]-a[2])-(c[1]-a[1])*(b[2]-a[2])
        for i in range(i0,i1+1):
            py=y0+(i+0.5137)*h
            for j in range(j0,j1+1):
                pz=z0+(j+0.4871)*h
                l1=((py-a[1])*(c[2]-a[2])-(c[1]-a[1])*(pz-a[2]))/det
                l2=((b[1]-a[1])*(pz-a[2])-(py-a[1])*(b[2]-a[2]))/det
                if l1>=0 and l2>=0 and l1+l2<=1:
                    x=a[0]+l1*(b[0]-a[0])+l2*(c[0]-a[0])
                    cross.setdefault((i,j),[]).append((x,1 if nx<0 else -1))   # nx<0: ray enters solid
    area=vol=0.0
    for hits in cross.values():
        hits.sort(); wnd=0; xin=None; L=0
        for x,s in hits:
            if wnd<=0 and wnd+s>0: xin=x
            if wnd>0 and wnd+s<=0 and xin is not None: L+=x-xin
            wnd+=s
        if L>0: area+=h*h; vol+=L*h*h
    return area,vol,(y0,y1,z0,z1)

def main():
    cd0 = float(sys.argv[1]) if len(sys.argv)>1 else 0.0376   # baseline CFD drag coefficient (results/baseline_fully_turbulent.json)
    here=os.path.dirname(os.path.abspath(__file__))
    stl=os.path.join(here,"..","geometry","stl","model.stl")
    if not os.path.exists(stl):
        import subprocess
        subprocess.run([sys.executable,os.path.join(here,"..","geometry","make_geometry.py")],check=True,stdout=subprocess.DEVNULL)
    sol=read_stl(stl)
    body=[t for k in ("fuselage","wing","htail","vtail") for t in sol[k]]
    A_mod,V_mod,ext=raycast(body)
    # sting portion inside the test section only (x < X_TS1)
    stg=[t for t in sol["sting"] if min(p[0] for p in t)<X_TS1]
    A_sts=max(0.0,raycast(body+stg)[0]-A_mod)    # extra frontal area of the sting that is not hidden behind the model
    C=A_TS                                   # test-section area at model station (nominal)
    span=2*WING_SEMI
    print("="*68); print(" MODEL-SCALE WIND TUNNEL - DESIGN CHECKS"); print("="*68)
    print(f" Test section            {W_TS:.3f} x {H_TS:.3f} m   A_TS={A_TS:.4f} m2   Dh={DH_TS:.3f} m   L/Dh={L_TS/DH_TS:.2f}")
    print(f" Contraction ratio       {CR:.2f}  (settling {W_SET}x{H_SET} m), length/inlet-Dh = {L_CON/(2*W_SET*H_SET/(W_SET+H_SET)):.2f}")
    print(f" Diffuser                area ratio {W_EX*H_EX/(W_TS1*H_TS1):.2f}, equiv. half-angle "
          f"{math.degrees(math.atan((math.sqrt(W_EX*H_EX)-math.sqrt(W_TS1*H_TS1))/2/L_DIF)):.1f} deg")
    print(f" Speed / Mach / Re_c     {U_TS} m/s / {U_TS/343:.3f} / {RE_C:.3g}   (c_bar={CBAR*1000:.1f} mm)")
    print(f" Inlet speed             {U_IN:.3f} m/s (continuity)")
    print("-"*68)
    print(f" Model span / TS width   {span:.3f}/{W_TS:.3f} = {span/W_TS:.2f}   (guideline <= 0.75-0.80)")
    print(f" Model length / TS length {FUS_L:.3f}/{L_TS:.3f} = {FUS_L/L_TS:.2f}")
    print(f" Frontal area model      {A_mod*1e4:.2f} cm2   ->  blockage S/C = {100*A_mod/C:.2f} %")
    print(f" + sting in TS           {A_sts*1e4:.2f} cm2   ->  total       = {100*(A_mod+A_sts)/C:.2f} %   (guideline < 5-7.5 %)")
    print(f" Model volume (union)    {V_mod*1e6:.1f} cm3")
    print("-"*68)
    # first-order corrections (closed rectangular test section)
    # Screening values: K1 depends on body fineness ratio and tau1 on the test-section aspect ratio. I took
    # round values from the Barlow/Rae/Pope charts because the purpose here is an order-of-magnitude check.
    K1_body, K1_wing, tau1 = 0.90, 0.52, 0.90
    V_f=math.pi*FUS_R**2*FUS_L*0.75             # approx fuselage volume
    eps_sb = tau1*(K1_body*V_f + K1_wing*(V_mod-V_f))/C**1.5
    eps_wb = S_REF/(4*C)*cd0
    print(f" Solid blockage  e_sb    {100*eps_sb:.2f} %   (Thom/Pope form, K1 & tau1 screening values)")
    print(f" Wake blockage   e_wb    {100*eps_wb:.2f} %   (S/4C * CD0, CD0={cd0}; unseparated)")
    eps=eps_sb+eps_wb
    print(f" Total e                 {100*eps:.2f} %   ->  q_c/q = (1+e)^2 = {(1+eps)**2:.4f},  U_c/U = {1+eps:.4f}")
    delta=0.25   # lift-interference factor, ~0.25 for a span ratio b/B = 0.72 (read from Pope's chart)
    CL=0.35
    a_up = delta*S_REF/C*CL/(2*math.pi)*180/math.pi
    print(f" Lift interference       d_alpha_up ~ {a_up:.3f} deg at CL={CL} (delta~{delta}, screening)")
    print("-"*68)
    # boundary layer growth in the test section (flat-plate turbulent, virtual origin at contraction exit)
    for L in (L_TS,):
        Re=U_TS*L/NU; dstar=0.046*L*Re**-0.2
        print(f" Wall BL d* at TS exit    {dstar*1000:.2f} mm (flat plate)  vs  wall divergence modelled {DELTA_WALL*1000:.1f} mm/wall")
        print(f"   -> effective area growth neglected by divergence: {100*(2*(W_TS+H_TS)*(dstar-DELTA_WALL))/A_TS:+.2f} %")
    import json; json.dump({"blockage_pct":100*A_mod/C,"blockage_with_sting_pct":100*(A_mod+A_sts)/C,"A_model_m2":A_mod,"A_sting_m2":A_sts,"V_model_m3":V_mod,"eps_sb_pct":100*eps_sb,"eps_wb_pct":100*eps_wb,"note":"model only, m=1, alpha=4 deg"},open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","results","blockage_m1.json"),"w"),indent=1)
    print("="*68)

if __name__=="__main__": main()
