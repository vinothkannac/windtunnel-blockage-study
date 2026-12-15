"""Single source of truth for the wind-tunnel project.

Every other script (geometry generator, case builders, post-processing, renderers) imports
this file, so a design change is made in exactly one place.  Lengths are in metres,
angles in degrees, speeds in m/s.

Two environment variables switch the configuration without editing the file:

    WT_M        model scale factor m (default 1.0).  The model is scaled about its pitch pivot
                and the test-section speed is set to 50/m, so the chord Reynolds number stays
                constant while the blockage changes (see README, "Study design").
    WT_FREEAIR  "1" replaces the tunnel by a 2.4 m x 2.4 m straight duct with the same x-stations.
                I use it as the "free-air" reference (blockage ~ 0.1 %).
"""
import math
import os

M = float(os.environ.get("WT_M", "1.0"))
FREEAIR = os.environ.get("WT_FREEAIR", "0") == "1"

# --------------------------------------------------------------------------- flow
# I keep the chord Reynolds number at ~2.1e5 for every model scale: a smaller model runs faster.
# At 50 m/s the Mach number is 0.146, so I treat the flow as incompressible (< 1 % density change).
U_TS = 50.0 / M          # nominal test-section speed [m/s]
NU = 1.5e-5              # kinematic viscosity of air at ~20 C [m^2/s]
RHO = 1.2                # air density [kg/m^3] (dimensional reporting only; the solver is kinematic)
ALPHA = 4.0              # model pitch angle [deg]: moderate lift, attached flow, well below stall
TU_IN = 0.01             # turbulence intensity at the settling-chamber inlet (after screens), 1 %
NUT_RATIO = 10.0         # inlet eddy-viscosity ratio nut/nu

# --------------------------------------------------------------------------- tunnel
# Closed-circuit-style layout with a closed rectangular test section.  Stations along x, inlet at x = 0.
# The 0.5 x 0.4 m test section is a typical size for a small university/industrial low-speed tunnel.
W_SET, H_SET = 1.20, 1.00        # settling chamber; with the test section this gives a contraction ratio of 6
W_TS, H_TS = 0.50, 0.40          # test-section entry (a ratio of 6 is a common compromise between
                                 # flow quality and tunnel length)
L_SET, L_CON, L_TS, L_DIF, L_EXT = 0.50, 1.10, 1.20, 1.40, 0.30
DELTA_WALL = 0.003               # wall divergence per wall over L_TS [m].  The wall boundary layer grows
                                 # by roughly this much (displacement thickness), so diverging the walls keeps
                                 # the streamwise pressure gradient close to zero.
W_EX, H_EX = 0.70, 0.56          # diffuser exit: area ratio ~1.9, equivalent half angle ~3.5 deg (no separation)
CON_XM = 0.5                     # matching point of the two-cubic contraction profile (symmetric S-curve)

if FREEAIR:
    W_SET = H_SET = W_TS = H_TS = W_EX = H_EX = 2.4
    DELTA_WALL = 0.0

X_CON0 = L_SET
X_TS0 = L_SET + L_CON
X_TS1 = X_TS0 + L_TS
X_DIF1 = X_TS1 + L_DIF
X_OUT = X_DIF1 + L_EXT
W_TS1, H_TS1 = W_TS + 2 * DELTA_WALL, H_TS + 2 * DELTA_WALL   # test-section exit dimensions

# --------------------------------------------------------------------------- model
# Generic swept-wing transport, sting mounted.  A 0.42 m fuselage corresponds to ~25 m at 1:60.
# The shape is deliberately generic: I am studying the tunnel, not a specific aircraft.
PIVOT_BODY_X = 0.200             # pitch/moment reference point on the model axis [model frame]
PIVOT_X = X_TS0 + 0.55           # pivot position in the tunnel frame (mid test section)
PIVOT_Z = 0.0                    # on the tunnel centreline

FUS_L, FUS_R = 0.420, 0.0225
FUS_NOSE_L, FUS_TAIL_X, FUS_BASE_R = 0.085, 0.280, 0.012

WING_X_ROOT = 0.150
WING_Z = -0.010                  # low wing
WING_SEMI = 0.180                # at m = 1 the span is 0.36 m = 72 % of the 0.5 m tunnel width
WING_C_ROOT, WING_C_TIP = 0.085, 0.032
WING_SWEEP_LE, WING_DIHEDRAL = 25.0, 4.0
WING_TWIST_TIP = -2.0            # washout: unloads the tip, as on a real transport wing
WING_NACA = (0.02, 0.4, 0.12)    # NACA 2412 (m, p, t)

HT_X, HT_Z, HT_SEMI, HT_C_ROOT, HT_C_TIP, HT_SWEEP, HT_INC, HT_T = 0.352, 0.004, 0.070, 0.040, 0.022, 30.0, -2.0, 0.10
VT_X, VT_H, VT_C_ROOT, VT_C_TIP, VT_SWEEP, VT_T = 0.332, 0.075, 0.060, 0.030, 35.0, 0.09

# Sting and support boom: the sting is straight and aligned with the tunnel axis, the model pitches on it.
STING_R, STING_OVERLAP = 0.008, 0.025
STING_L1, STING_L2, BOOM_R = 0.35, 0.70, 0.030        # straight part, cone, boom radius

# Uniform model scaling about the pivot (the pivot position in the tunnel stays fixed).
for _n in ("PIVOT_BODY_X", "FUS_L", "FUS_R", "FUS_NOSE_L", "FUS_TAIL_X", "FUS_BASE_R", "WING_X_ROOT", "WING_Z",
           "WING_SEMI", "WING_C_ROOT", "WING_C_TIP", "HT_X", "HT_Z", "HT_SEMI", "HT_C_ROOT", "HT_C_TIP", "VT_X", "VT_H",
           "VT_C_ROOT", "VT_C_TIP", "STING_R", "STING_OVERLAP", "STING_L1", "STING_L2", "BOOM_R"):
    globals()[_n] *= M

# --------------------------------------------------------------------------- derived quantities
A_SET = W_SET * H_SET
A_TS = W_TS * H_TS
CR = A_SET / A_TS                                   # contraction ratio
U_IN = U_TS * A_TS / A_SET                          # inlet speed from continuity
DH_TS = 4 * A_TS / (2 * (W_TS + H_TS))              # hydraulic diameter of the test section


def wing_chord(y):
    """Local wing chord at spanwise station y (linear taper)."""
    return WING_C_ROOT + (WING_C_TIP - WING_C_ROOT) * abs(y) / WING_SEMI


S_HALF = 0.5 * (WING_C_ROOT + WING_C_TIP) * WING_SEMI           # half-wing reference area (includes the covered root)
S_REF = 2 * S_HALF
_lam = WING_C_TIP / WING_C_ROOT
CBAR = 2 / 3 * WING_C_ROOT * (1 + _lam + _lam ** 2) / (1 + _lam)  # mean aerodynamic chord of a tapered wing
RE_C = U_TS * CBAR / NU

if __name__ == "__main__":
    for key in ("CR", "U_IN", "DH_TS", "X_TS0", "X_TS1", "X_OUT", "S_REF", "CBAR", "RE_C", "PIVOT_X"):
        print(f"{key:8s} {globals()[key]:.5g}")
