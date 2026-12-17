# Inflow ramp: 2D NACA 2412, ramped inflow angle against quasi-steady

*Made with AI assistance.*

> **Mesh check added 2026-12-17.** With a thickening wake and a 1.5x finer mesh, steady C_L is 0.309 at
> 0 deg and 0.627 at 4 deg (here: 0.292 and 0.624). C_L at 0 deg stays above the inviscid panel value (0.258),
> which is unexplained. A different mesh design gives about 10 % more lift at 4 deg (see [wall interference](../wall_interference/README.md)).
> Steady pressure residuals are only about 1e-2.

Chord 62.5 mm, 50 m/s, Re about 2.1e5, k-omega SST (fully turbulent), far field at 30 chords,
48,000-cell C-grid. Nine steady runs (0 to 16 deg, `simpleFoam`) form the quasi-steady curve.
Two ramps (`pimpleFoam`, 0 to 16 deg, reduced rate k = 0.01 and 0.04) turn the whole freestream
with a matching uniform momentum source (inflow-angle change without pitch rotation).

![Ramp against quasi-steady](results/ramp_vs_quasisteady.png)

## Animations

Both ramps at matching inflow angles ([MP4](results/ramp_flow.mp4)):

![Flow speed, lift and drag during a slow and a fast ramp](results/ramp_flow.gif)

Vorticity over four shedding periods of the k = 0.04 ramp at 16 deg, St about 1.9 ([MP4](results/hold_vorticity.mp4)):

![Vorticity behind the section with the inflow held at 16 deg](results/hold_vorticity.gif)

The flow fields come from a second run of each ramp that saves snapshots (`run_snapshots.sh`). It matches the
published force histories to within 0.004 in C_L below 12 deg and 0.021 during the 16 deg hold.

## Results

| | Quasi-steady | k = 0.01 | k = 0.04 |
|---|---|---|---|
| C_L at 8 deg | 0.983 | 0.891 | 0.868 |
| C_D at 8 deg | 0.023 | 0.044 | 0.064 |
| C_L at 15 deg | 1.21 | 1.41 | 1.34 |

At 4 and 8 deg the ramps give less lift and more drag than quasi-steady. Above about 12 deg the steady
lift peaks and falls while both ramps keep rising (delayed stall).

## Checks and limits

* Time step (k = 0.04 only, 4 and 2 microseconds): C_L differs by 0.008 at 4 deg and by 0.004 or less
  at 8 to 15 deg. At 4 deg this is not small against the unsteady effect (0.018).
* Before the ramp the unsteady solver gives C_L = 0.285, the steady solver 0.292 (2.5 % offset).
* No mesh-independence study, no experimental comparison, 2D, fully turbulent. Treat stall with caution.
* The ramp needed `phi` copied from the steady run and a PISO-style loop (one outer, four pressure
  correctors) with a fixed time step; other settings tried went unstable.

## Run

    ./run_study.sh                                  # steady sweep, then ramps; 4 cores, a few hours
    ../../.venv/bin/python postprocess.py            # results/
    ./run_snapshots.sh                             # ramps again with field snapshots; 4 cores, about 1.5 h
    ../../.venv/bin/python animate.py         # GIFs and MP4s; uses ../common/filters.py
