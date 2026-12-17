# Wall interference: NACA 2412 between tunnel walls, against near-open air, with classical blockage correction

*Made with AI assistance.*

Steady k-omega SST, Re about 2.1e5, chord 62.5 mm, slip walls. The aerofoil is rotated in the mesh
(flow between walls cannot be turned). Tunnel height 0.4 m (c/h = 0.156); the reference is a 1.2 m tall domain
built with the **same mesh design**, so the difference is mostly the walls.

![Wall interference and correction](results/blockage_comparison.png)

| Angle | C_L near-open | C_L tunnel | C_L corrected | left after correction |
|---|---|---|---|---|
| 4 | 0.692 | 0.717 | 0.711 | +2.4 % |
| 6 | 0.862 | 0.892 | 0.884 | +2.3 % |
| 8 | 1.005 | 1.036 | 1.026 | +1.8 % |
| 10 | 1.158 | 1.187 | 1.175 | +1.5 % |

* Walls raise C_L by 2.5 to 3.6 %. The classical correction removes about a third to 40 % of that.
* C_D differs by 0.0007 or less before correction and 0.0009 or less after: no clear blockage effect on drag.
* 0 and 2 deg are left out (the reference domain did not converge); above 10 deg the tunnel does not converge.

## Limits

* **Absolute lift depends on the mesh design:** at 4 deg this design gives 0.692, the inflow-ramp design gives 0.627.
  Compare differences within this study, not absolute values against that study.
* This design is not validated: its NACA 0012 check diverged.
* The reference domain still has about 1/9 of the tunnel's wall effect.
* The correction formulas were written from memory and not checked against the sources.
* Slip walls (no wall boundary layer), no mesh-independence study for this design, no experiment.
* No unsteady (pitching) runs between walls.

## Run

    ./run_study.sh && ../../.venv/bin/python blockage_correction.py      # 4 cores
