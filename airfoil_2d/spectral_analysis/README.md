# Filtering, spectra and uncertainty of the inflow ramps

*Made with AI assistance.*

![Filtered histories and spectra](results/filtered_and_psd.png)

* **Filter:** zero-phase windowed-sinc low-pass at 4 kHz (St = f c / U = 5).
* **Spectra:** Welch, during the 10 chord-time hold at 16 deg. Both ramps show a periodic oscillation at
  St = 1.8 to 2.0, vortex shedding: the [vorticity animation](../inflow_ramp/results/hold_vorticity.gif)
  (k = 0.04 only) shows vortices rolling up behind the trailing edge. It persists at half the time step
  (St 2.0, similar amplitude). Resolution is only St = 0.2 and the record is short.
  The hold still drifts, so means are not statistically steady values.
* **Uncertainty** (`results/uncertainty.csv`): root-sum-square of steady iteration scatter, filtered-out
  signal, time step (from k = 0.04, applied to both ramps) and the unsteady/steady solver offset at 0 deg.

| Ramp minus quasi-steady, C_L | 4 deg | 8 deg | 12 deg | 15 deg |
|---|---|---|---|---|
| k = 0.01 | -0.055 | -0.092 | +0.004 | +0.204 |
| k = 0.04 | -0.018 | -0.115 | -0.053 | +0.131 |
| 2 x numerical uncertainty | 0.023 | 0.018 | 0.017 | 0.021 |

Exceptions to "larger than the numerical noise": k = 0.01 at 12 deg and k = 0.04 at 4 deg.

**Mesh error is not in this budget.** Different mesh designs differ by about 10 % in steady lift, which is as
large as most of these differences. Both sides of each difference use one mesh, so part of the error should
cancel, but the ramps were not repeated on another mesh to show it.

## Run

    ../../.venv/bin/python analyse.py
