#!/usr/bin/env python3
"""Generate the tunnel and model surfaces as STL files (pure Python, no dependencies).

I generate the geometry in code instead of drawing it in CAD so that the whole study can be re-run
with a different model scale or tunnel size by changing one number in params.py.

    tunnel.stl   regions inlet, outlet, walls               (closed surface; its interior is the flow domain)
    model.stl    regions fuselage, wing, htail, vtail, sting (each a closed solid with outward normals)

Every solid is checked for watertightness (each edge shared by exactly two triangles) because
snappyHexMesh needs closed surfaces.

Usage:  python3 make_geometry.py [output_dir]      (default: geometry/stl)
"""
import math, os, sys
from params import *

d2r = math.pi/180
def sub(a,b): return (a[0]-b[0],a[1]-b[1],a[2]-b[2])
def cross(a,b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def dot(a,b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]

# ------------------------------------------------------------ helpers
def quad(a,b,c,d): return [(a,b,c),(a,c,d)]

def loft(rings):
    """Closed solid from a list of equally sized point rings, with fan-triangulated end caps."""
    tris=[]; n=len(rings[0])
    for i in range(len(rings)-1):
        for j in range(n):
            k=(j+1)%n
            tris+=quad(rings[i][j],rings[i][k],rings[i+1][k],rings[i+1][j])
    for ring,flip in ((rings[0],True),(rings[-1],False)):
        c=tuple(sum(p[m] for p in ring)/n for m in range(3))
        for j in range(n):
            a,b=ring[j],ring[(j+1)%n]
            tris.append((b,a,c) if flip else (a,b,c))
    return tris

def signed_volume(tris):
    return sum(dot(a,cross(b,c)) for a,b,c in tris)/6

def outward(tris):
    return tris if signed_volume(tris)>0 else [(a,c,b) for a,b,c in tris]

def naca4(m,p,t,n=28,x_te=0.985):
    """NACA 4-digit section as a ring of (x, z) points: leading edge -> upper surface -> trailing edge -> lower surface.

    The trailing edge is truncated at x = 0.985 c.  I accept a very thin blunt trailing edge because a
    sharp one produces degenerate triangles that snappyHexMesh cannot snap to.  Points are cosine-spaced
    so the leading-edge curvature is well resolved.
    """
    xs=[x_te*0.5*(1-math.cos(math.pi*i/n)) for i in range(n+1)]
    up,lo=[],[]
    for x in xs:
        yt=5*t*(0.2969*math.sqrt(x)-0.1260*x-0.3516*x**2+0.2843*x**3-0.1036*x**4)
        if m>0:
            yc=m/p**2*(2*p*x-x*x) if x<p else m/(1-p)**2*((1-2*p)+2*p*x-x*x)
            dy=2*m/p**2*(p-x) if x<p else 2*m/(1-p)**2*(p-x)
        else: yc=dy=0
        th=math.atan(dy)
        up.append((x-yt*math.sin(th),yc+yt*math.cos(th)))
        lo.append((x+yt*math.sin(th),yc-yt*math.cos(th)))
    return up+lo[-2:0:-1]            # no duplicate LE / TE points

def section(af,xle,c,twist,quarter=0.25):
    ct,st=math.cos(twist*d2r),math.sin(twist*d2r)
    out=[]
    for x,z in af:
        xr,zr=(x-quarter)*c,z*c
        out.append((xle+quarter*c+xr*ct+zr*st, -xr*st+zr*ct))   # twist about the quarter chord, positive = nose up
    return out

# ------------------------------------------------------------ model components (body frame: nose at x=0, x aft, z up)
def fuselage():
    """Body of revolution: elliptic nose, cylindrical centre section, cosine-blended boat tail."""
    pts=[]
    n1=14
    for i in range(n1+1):                       # elliptic nose; stations clustered towards the tip (power 1.6)
        x=FUS_NOSE_L*(i/n1)**1.6
        r=FUS_R*math.sqrt(max(0,1-((FUS_NOSE_L-x)/FUS_NOSE_L)**2)); pts.append((x,max(r,2e-4)))
    for i in range(1,9):
        pts.append((FUS_NOSE_L+(FUS_TAIL_X-FUS_NOSE_L)*i/8,FUS_R))
    nt=16
    for i in range(1,nt+1):                     # cosine-blended boat tail
        s=i/nt; b=0.5*(1-math.cos(math.pi*s))
        pts.append((FUS_TAIL_X+(FUS_L-FUS_TAIL_X)*s, FUS_R+(FUS_BASE_R-FUS_R)*b))
    rings=[[ (x,r*math.cos(2*math.pi*j/36),r*math.sin(2*math.pi*j/36)) for j in range(36)] for x,r in pts]
    return loft(rings)

def wing():
    """Swept, tapered, twisted wing with dihedral, built from root and tip sections (two spanwise panels)."""
    m,p,t=WING_NACA; af=naca4(m,p,t); rings=[]
    for y in (-WING_SEMI,0.0,WING_SEMI):
        a=abs(y)/WING_SEMI
        xle=WING_X_ROOT+abs(y)*math.tan(WING_SWEEP_LE*d2r)
        zle=WING_Z+abs(y)*math.tan(WING_DIHEDRAL*d2r)
        pts=section(af,xle,wing_chord(y),WING_TWIST_TIP*a)
        rings.append([(x,y,zle+z) for x,z in pts])
    return loft(rings)

def htail():
    """Horizontal tail: symmetric section, swept and tapered, with a fixed incidence."""
    af=naca4(0,0.4,HT_T,n=20); rings=[]
    for y in (-HT_SEMI,0.0,HT_SEMI):
        a=abs(y)/HT_SEMI; c=HT_C_ROOT+(HT_C_TIP-HT_C_ROOT)*a
        pts=section(af,HT_X+abs(y)*math.tan(HT_SWEEP*d2r),c,HT_INC)
        rings.append([(x,y,HT_Z+z) for x,z in pts])
    return loft(rings)

def vtail():
    """Vertical tail: symmetric section, swept and tapered; thickness in y, span in z."""
    af=naca4(0,0.4,VT_T,n=20); rings=[]
    for s in (0.0,VT_H):
        a=s/VT_H; c=VT_C_ROOT+(VT_C_TIP-VT_C_ROOT)*a
        pts=section(af,VT_X+s*math.tan(VT_SWEEP*d2r),c,0.0)
        rings.append([(x,z,s) for x,z in pts])       # thickness in y, span in z
    return loft(rings)

def pitch(p):
    """Rotate a model-frame point nose-up by ALPHA about the pivot and place it in the tunnel frame."""
    x,y,z=p[0]-PIVOT_BODY_X,p[1],p[2]
    ca,sa=math.cos(ALPHA*d2r),math.sin(ALPHA*d2r)
    return (PIVOT_X+x*ca+z*sa, y, PIVOT_Z-x*sa+z*ca)

def sting():
    """Sting and support boom: stays aligned with the tunnel axis while the model pitches on it."""
    xb,_,zb=pitch((FUS_L,0,0))                  # centre of the base of the pitched fuselage
    x0=xb-STING_OVERLAP
    prof=[(x0,STING_R),(xb+STING_L1,STING_R),(xb+STING_L1+STING_L2,BOOM_R),(X_OUT+0.10,BOOM_R)]
    xs=[]
    for (xa,ra),(xc,rc) in zip(prof[:-1],prof[1:]):
        k=max(2,int((xc-xa)/0.05)); xs+=[(xa+(xc-xa)*i/k,ra+(rc-ra)*i/k) for i in range(k)]
    xs.append(prof[-1])
    rings=[[ (x,r*math.cos(2*math.pi*j/32),zb+r*math.sin(2*math.pi*j/32)) for j in range(32)] for x,r in xs]
    return loft(rings)

# ------------------------------------------------------------ tunnel
def contraction_f(s):
    """Two-cubic contraction profile, 0 at the inlet and 1 at the test-section entry.

    The wall slope is zero at both ends, which avoids a curvature discontinuity that would cause
    separation at the contraction exit or a velocity overshoot at the entry."""
    xm=CON_XM
    return s**3/xm**2 if s<xm else 1-(1-s)**3/(1-xm)**2

def tunnel_stations():
    """(x, width, height) of the tunnel cross-section at each station along the flow path."""
    st=[(0.0,W_SET,H_SET),(X_CON0,W_SET,H_SET)]
    n=40
    for i in range(1,n+1):
        s=i/n; f=contraction_f(s)
        st.append((X_CON0+s*L_CON, W_SET+(W_TS-W_SET)*f, H_SET+(H_TS-H_SET)*f))
    st.append((X_TS1,W_TS1,H_TS1))
    st.append((X_DIF1,W_EX,H_EX)); st.append((X_OUT,W_EX,H_EX))
    return st

def tunnel():
    """Tunnel surface as three regions (walls, inlet, outlet) with normals pointing out of the flow volume."""
    st=tunnel_stations(); walls=[]
    def corners(x,w,h): return [(x,-w/2,-h/2),(x,w/2,-h/2),(x,w/2,h/2),(x,-w/2,h/2)]
    for a,b in zip(st[:-1],st[1:]):
        ca,cb=corners(*a),corners(*b)
        for j in range(4):
            k=(j+1)%4; walls+=quad(ca[j],ca[k],cb[k],cb[j])
    c0,c1=corners(*st[0]),corners(*st[-1])
    inlet=quad(c0[0],c0[3],c0[2],c0[1]); outlet=quad(c1[0],c1[1],c1[2],c1[3])
    t=walls+inlet+outlet
    if signed_volume(t)<0:      # make normals point out of the flow volume
        walls,inlet,outlet=[[(a,c,b) for a,b,c in s] for s in (walls,inlet,outlet)]
    return {"walls":walls,"inlet":inlet,"outlet":outlet}

# ------------------------------------------------------------ output
def write_stl(path,solids):
    with open(path,"w") as f:
        for name,tris in solids.items():
            f.write(f"solid {name}\n")
            for a,b,c in tris:
                n=cross(sub(b,a),sub(c,a)); l=math.sqrt(dot(n,n)) or 1
                f.write(f" facet normal {n[0]/l:.6e} {n[1]/l:.6e} {n[2]/l:.6e}\n  outer loop\n")
                for p in (a,b,c): f.write(f"   vertex {p[0]:.7e} {p[1]:.7e} {p[2]:.7e}\n")
                f.write("  endloop\n endfacet\n")
            f.write(f"endsolid {name}\n")

def edge_check(tris,name):
    """A closed (watertight) surface uses every edge exactly twice; report any edge that does not."""
    key=lambda p:(round(p[0],7),round(p[1],7),round(p[2],7))
    e={}
    for a,b,c in tris:
        for p,q in ((a,b),(b,c),(c,a)):
            k=tuple(sorted((key(p),key(q)))); e[k]=e.get(k,0)+1
    bad=sum(1 for v in e.values() if v!=2)
    print(f"  {name:9s} tris={len(tris):6d}  volume={signed_volume(tris):.4e} m3  non-manifold edges={bad}")

if __name__=="__main__":
    out=sys.argv[1] if len(sys.argv)>1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),"stl")
    os.makedirs(out,exist_ok=True)
    parts={"fuselage":fuselage(),"wing":wing(),"htail":htail(),"vtail":vtail()}
    model={k:outward([tuple(pitch(p) for p in t) for t in v]) for k,v in parts.items()}
    model["sting"]=outward(sting())
    print("model parts:"); [edge_check(v,k) for k,v in model.items()]
    write_stl(os.path.join(out,"model.stl"),model)
    tun=tunnel(); write_stl(os.path.join(out,"tunnel.stl"),tun)
    print("tunnel regions:",{k:len(v) for k,v in tun.items()})
    print("written to",os.path.abspath(out))
