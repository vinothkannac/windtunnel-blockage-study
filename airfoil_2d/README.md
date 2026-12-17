# 2D aerofoil study: unsteady inflow, wall effects and uncertainty (2D NACA 2412, Re 2.1e5)

*Made with AI assistance.*

| Part | Main result | Confidence |
|---|---|---|
| [Inflow ramp](inflow_ramp/README.md) | Less lift and more drag than quasi-steady up to about 8 deg; delayed stall | Trend only; one mesh |
| [Wall interference](wall_interference/README.md) | Walls add 2.5 to 3.6 % lift; classical correction leaves 1.5 to 2.4 % | Differences only |
| [Spectra and uncertainty](spectral_analysis/README.md) | Oscillation at St about 2 at 16 deg | Mesh error not budgeted |
| [Verification](verification/README.md): NASA NACA 0012 | Lift within about 5 % on the medium mesh; drag uncertain by about 20 % | |

## The ramps in motion

![Flow speed, lift and drag during a slow and a fast ramp](inflow_ramp/results/ramp_flow.gif)

![Vorticity behind the section with the inflow held at 16 deg](inflow_ramp/results/hold_vorticity.gif)

## Plots

![Ramp against quasi-steady](inflow_ramp/results/ramp_vs_quasisteady.png)
![Walls](wall_interference/results/blockage_comparison.png)

All 2D, fully turbulent, with no experimental comparison. Do not compare absolute values with the 3D base study.

## Layout

    common/              case builder, filter and plot style shared by the studies
    inflow_ramp/         steady polar and ramped inflow angle, plots and animations
    wall_interference/   tunnel walls against a near-open domain, classical correction
    spectral_analysis/   filtering, power spectra, uncertainty
    verification/        NASA NACA 0012 check and mesh refinement

Raw OpenFOAM cases (`*/cases/`) are generated output and are not in the repository.

## Open items

* Lift differs by about 10 % between the two mesh designs, and C_L at 0 deg is above the inviscid value.
* The ramps were not repeated on a second mesh. Pitching ramps between walls were not attempted.
* The correction formulas were not checked against Barlow, Rae and Pope.
