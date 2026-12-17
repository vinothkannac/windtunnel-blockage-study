# Set-up checks

*Made with AI assistance.*

NASA Turbulence Modeling Resource, 2D NACA 0012, Re = 6e6, 10 deg, inflow-ramp mesh design (`naca0012.py`, `naca0012_sensitivity.py`):

| | coarse | medium | fine | NASA codes (SSTm) |
|---|---|---|---|---|
| C_L | 1.149 | 1.131 | 1.118 | 1.078 to 1.084 |
| C_D | 0.0159 | 0.0137 | 0.0102 | 0.0124 |

Lift approaches the reference with refinement (extrapolation about 1.09). Drag does not settle: treat
C_D as uncertain by about 20 %. Removing the limiter on the pressure gradient made runs diverge.

`naca2412_mesh_refinement.py` (the actual case, two meshes): C_L 0.297 / 0.309 at 0 deg and 0.626 / 0.627 at 4 deg.

Reference: https://tmbwg.github.io/turbmodels/naca0012_val_sst.html. Differences from it: incompressible,
far field at 100 chords without vortex correction, own mesh.
