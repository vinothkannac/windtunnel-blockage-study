# Low-speed wind tunnel design and CFD study, with a 2D aerofoil study

*Made with AI assistance.*

This repository holds two CFD studies in OpenFOAM v2606 that share the same aerofoil section (NACA 2412),
chord and Reynolds number (2.1·10⁵).

| | Question | Main result |
|---|---|---|
| [**Part 1: wind tunnel**](#part-1-wind-tunnel-design-and-blockage-study) (3D, steady) | How does model blockage in a closed test section change lift, drag and wing flow state? | Lift rises 1.8 % to 16.6 % above free air at 1.1 % to 3.3 % blockage |
| [**Part 2: 2D aerofoil**](#part-2-2d-aerofoil-study) (unsteady and steady) | How do a changing inflow angle and tunnel walls affect the aerofoil? | Delayed stall on the ramps; walls add 2.5 % to 3.6 % lift |

## Part 1: wind tunnel design and blockage study

I designed a small low-speed wind tunnel with a closed test section, mounted a generic swept-wing transport
model on a sting in it, and used CFD to study how the **blockage** of the model (its frontal area relative to the
test-section area) changes the measured lift, drag and wing flow state compared with the same model in free air.

![Model size inside the test section for three scales](docs/images/07_blockage_by_model_scale.png)

### 1. Summary

| | |
|---|---|
| **Question** | At constant chord Reynolds number, how do lift, drag and the laminar/turbulent state of the wing change as the model grows from 1 % to 3 % blockage in a closed test section? |
| **Tunnel** | 0.50 × 0.40 × 1.20 m closed test section, contraction ratio 6, 3.5° diffuser, 4.5 m long, 50 m/s |
| **Model** | Generic swept-wing transport half-model (NACA 2412, 25° sweep, 4° dihedral, 4° incidence on a sting), 420 mm fuselage |
| **Method** | Steady RANS in OpenFOAM v2606: k-ω SST with the Langtry–Menter γ-Reθ transition model, wall-resolved model boundary layers, 1.2–1.9 M cells per case |
| **Study** | 5 model scales (0.7 to 1.2, blockage 1.1 to 3.3 %) plus a free-air reference, plus empty-tunnel calibration runs |
| **Result** | Lift rises with blockage, **+1.8 % (1.1 % blockage) to +16.6 % (3.3 %) above the free-air C_L**, after correcting for the measured empty-tunnel dynamic pressure. Tunnel drag is 18–20 % *below* free air at every scale, with no clear trend, so I do not attribute it to blockage. |

Short version of what I learned: blockage inflates lift roughly in proportion to the model size, as classical theory predicts in direction; the drag difference is the same size at all scales, so it looks like an offset between the free-air and tunnel set-ups (or mesh sensitivity) and not a blockage effect; the transition location barely moved (x/c = 0.98–1.0 in every case).

### 2. Figures

| | |
|---|---|
| ![Isometric view of the model](docs/images/01_model_isometric.png) | ![Tunnel layout](docs/images/04_tunnel_layout.png) |
| ![Calibration](docs/images/08_empty_tunnel_calibration.png) | ![Results](docs/images/09_results_summary.png) |

All figures are in `docs/images/` (model three-view, six-view, tunnel isometric and four-view are there too).
The animation shows the model growing inside the test section, in front, plan and side view, while the simulated
results build up beneath it ([MP4](results/blockage_sweep.mp4)).

![Blockage sweep: model growing in the test section with lift, drag and wing flow state](results/blockage_sweep.gif)

### 3. Study design and why I chose it

**Constant Reynolds number.** I scale the model by a factor *m* (0.7 to 1.2) and run it at U = 50/*m* m/s, so the
chord Reynolds number is 2.1·10⁵ in every case. A smaller model in the same tunnel is run faster. This isolates
blockage: if I kept the speed fixed, Reynolds number and blockage would change together and I could not tell
which one caused a difference. The Mach number stays below 0.2 (0.146 at 50 m/s), so I treat the flow as incompressible.

**Free-air reference.** The reference is the same model in a 2.4 × 2.4 m straight duct with slip walls (blockage
about 0.1 %, not exactly zero). I used this instead of an unbounded domain because it uses the same mesh recipe and
solver settings as the tunnel cases, so differences come from the walls and not from the numerics.

**Half model.** I model only y ≥ 0 with a symmetry plane at y = 0. At zero sideslip the flow is symmetric, so this
halves the cell count (the only reason a 1.2 M-cell wall-resolved case fits in 7 GB of memory). Forces are half-model
values and the reference area is half the wing area.

**Low Reynolds number is intentional.** At Re_c ≈ 2·10⁵ a large part of the wing boundary layer is laminar, which is
typical for small tunnel models. It is also where I expected blockage to matter more than for a fully turbulent flow,
because it changes the local speed and with it the transition behaviour. That is why I use a transition model and why
the mesh is wall-resolved.

**Angle of attack 4°.** Moderate lift with attached flow, well below stall. I did not test other angles, so the
conclusions apply to this condition only.

### 4. Tunnel design

| Parameter | Value | Why I chose it |
|---|---|---|
| Test section | 0.50 × 0.40 m, 1.20 m long (L/D_h = 2.7) | Typical size for a small university or industrial low-speed tunnel; long enough for the model plus a wake length |
| Contraction ratio | 6 (settling chamber 1.20 × 1.00 m) | A common compromise between flow quality (the contraction reduces turbulence and non-uniformity) and tunnel length |
| Contraction shape | Two matched cubics, 1.10 m long | Zero wall slope at both ends avoids separation at the exit and a velocity overshoot at the test-section entry |
| Wall divergence | 3 mm per wall over the test section | The wall boundary-layer displacement thickness grows by about 2.6 mm over this length (flat-plate estimate), so diverging the walls keeps the pressure gradient near zero |
| Diffuser | 1.40 m, exit 0.70 × 0.56 m (area ratio 1.9, equivalent half angle 3.5°) | Small angle, so no separation |
| Overall length | 4.5 m | settling 0.5 + contraction 1.1 + test 1.2 + diffuser 1.4 + extension 0.3 |

![Tunnel isometric view](docs/images/05_tunnel_isometric.png)

![Tunnel four views](docs/images/06_tunnel_four_views.png)

`analysis/blockage.py` checks these numbers. For the nominal model it finds a frontal area of 46.3 cm², i.e. **2.31 %
blockage**, a span-to-width ratio of 0.72 (guideline: below 0.75–0.80) and a model length of 35 % of the test-section
length. First-order estimates of the classical corrections give a solid blockage of 0.52 %, a wake blockage of 0.10 %
and a lift-interference upwash of about 0.08° at C_L = 0.35. I use those only as a screening check; the study itself
is the CFD comparison.

### 5. Model

Generic swept-wing transport at roughly 1:60 (a 0.42 m fuselage is about 25 m at full scale), built from
parameters in `geometry/params.py`: NACA 2412 wing with 25° leading-edge sweep, 4° dihedral, 2° washout and a
taper ratio of 0.38; horizontal and vertical tails; a straight sting plus support boom aligned with the tunnel axis
while the model pitches on it. The shape is deliberately generic, because I am studying the tunnel and not a
specific aircraft. At *m* = 1 the span is 0.36 m (72 % of the tunnel width).

![Three-view drawing](docs/images/02_model_three_view.png)

![Six views of the model](docs/images/03_model_six_views.png)

### 6. Numerical setup and the reasons for it

| Choice | Reason |
|---|---|
| **k-ω SST with Langtry–Menter γ-Reθ transition** (`kOmegaSSTLM`) | The wing is partly laminar at this Reynolds number. A fully turbulent model would hide any influence of blockage on transition and would over-predict drag |
| **Wall-resolved layers on the model** (6 prism layers, first cell 3·10⁻⁵ m, ratio 1.4) | The transition model needs y⁺ of order 1. Thicker stacks collapsed on the thin trailing edges and tails, finer first layers failed to extrude (coverage 7–50 %), so this is the thinnest set-up that gave 80–88 % layer coverage |
| **Wall functions on the tunnel walls** | The test-section wall flow is not the object of the study, and resolving it would cost several million more cells |
| **Constant cells per chord** (background cell = 0.05 *m* m) | My first sweep used a fixed 0.78 mm surface cell, so the model was resolved by 56 cells per chord at *m* = 0.7 but 96 at *m* = 1.2. That alone changed the drag by up to 18 % and nearly gave me a false drag trend, so I re-meshed all cases |
| **SIMPLE with consistent corrections (SIMPLEC)**, relaxation 0.8 | Stable and fast for steady RANS at this mesh quality |
| **First-order upwind for the first 150 iterations** | From a uniform start the second-order scheme diverged within three iterations on several meshes, in a few skewed cells at the wing leading edge and root. Plain k-ω SST diverged identically, so the transition model is not the cause. After 150 iterations the field is smooth and I switch to the production schemes |
| **1200 iterations, forces averaged over the last 150** | Forces were steady to 0.1–0.4 % of C_L by then. Residuals did not reach 10⁻⁶ (see limitations) |
| **Inlet turbulence 1 %, viscosity ratio 10** at the settling-chamber inlet | Typical after screens. The turbulence at the model is far lower because the contraction and decay reduce it; I measured this instead of assuming it (next section) |

Mesh statistics for the final cases: 1.16 to 1.94 million cells, maximum non-orthogonality 64–65°, one or two highly
skewed faces (skewness 4.6–5.1) per mesh at the wing root or leading edge. Each case needs 1.5–3 h on 5 cores.

![Force convergence](docs/images/10_force_convergence.png)

The figure shows C_L and C_D against iteration for all six cases. The dotted line marks the switch from first- to
second-order schemes at iteration 150, which causes the visible jump in drag. After about iteration 300 the lift is steady to a
few tenths of a percent; the tunnel drag wanders by a few percent around its mean, which is why I average over the
last 150 iterations. The free-air curves are smoother than the tunnel ones.

### 7. Empty-tunnel calibration

I added this step after noticing that my free-air reference used an *estimated* freestream turbulence. I ran the
empty tunnel with the same turbulence model and read the centreline values at the model station
(`sweep/make_empty.py`):

* **Turbulence at the model:** k = 0.034 m²/s², ω = 84 s⁻¹ (Tu ≈ 0.29 %). My earlier estimate for the free-air
  case was six times too low, because the contraction amplifies k from 0.009 at the inlet to 0.036 at the test
  section.
* **Speed at the model:** the empty-tunnel centreline speed at the pivot is 50.9 m/s, not the nominal 50 m/s.
  That is +1.8 % in speed and **+3.7 % in dynamic pressure**. I had normalised all tunnel force coefficients by
  the nominal value, so they were inflated by 3.7 % against free air. `sweep/extract.py` now divides tunnel
  coefficients by the measured empty-tunnel dynamic pressure (the uncorrected values are stored as `*_raw`), which
  is the standard way to reference tunnel data.
* **Free-air inlet:** I inverted the freestream decay of the SST equations to find the free-air inlet k and ω that
  give the same values at the model nose, then verified this on an empty free-air duct: k = 0.03394 against 0.03395
  in the tunnel, ω = 83.97 against 83.99. The decay curves overlap through the whole model region.

![Calibration](docs/images/08_empty_tunnel_calibration.png)

### 8. Results

All coefficients are half-model values referenced to the measured empty-tunnel dynamic pressure
(`sweep/extract.py`). dC is the change against the free-air reference (C_L = 0.4131, C_D = 0.03135, C_M = −0.0037).

| Case | Blockage | U (m/s) | C_L | C_D | C_M | dC_L | dC_D |
|---|---|---|---|---|---|---|---|
| m0.70 | 1.13 % | 71.4 | 0.4206 | 0.02521 | −0.0203 | +1.8 % | −19.6 % |
| m0.85 | 1.67 % | 58.8 | 0.4346 | 0.02654 | −0.0193 | +5.2 % | −15.3 % |
| m1.00 | 2.31 % | 50.0 | 0.4384 | 0.02494 | −0.0091 | +6.1 % | −20.4 % |
| m1.10 | 2.80 % | 45.5 | 0.4606 | 0.02579 | −0.0264 | +11.5 % | −17.7 % |
| m1.20 | 3.33 % | 41.7 | 0.4816 | 0.02577 | −0.0376 | +16.6 % | −17.8 % |
| free air | ≈0.1 % | 50.0 | 0.4131 | 0.03135 | −0.0037 | – | – |

![Results summary](docs/images/09_results_summary.png)

* **Lift.** C_L increases steadily with blockage, by about 5 % per percentage point of blockage over this range.
  The direction agrees with classical solid-blockage theory. The first-order estimate in `analysis/blockage.py`
  (solid plus wake blockage of about 0.6 % in speed at 2.3 % blockage, roughly 1.2 % in dynamic pressure) is smaller
  than the CFD change of +6 % at that scale, so I do not claim the screening numbers explain it.
* **Drag.** Tunnel C_D is 15–20 % lower than free air in every case and does not follow blockage (the m1.00 case
  is lower than m0.85). Given the mesh uncertainty of up to 18 % in drag (section 9) and the fact that the
  free-air case uses a different domain, I cannot separate a physical effect from a set-up offset. I would not
  quote a drag correction from this study.
* **Flow state.** The mean intermittency on the upper wing (0.035–0.036) and the fraction of separated wing area
  (below 0.11 % everywhere) hardly change between cases, and the transition location at the 50 % and 75 % span
  stations stays at x/c = 0.98–1.0 in all cases, i.e. near the trailing edge. In this set-up blockage up to 3.3 % did not change the laminar/turbulent
  state of the wing in a way I can resolve.
![Wing upper surface](docs/images/11_wing_surface.png)

  The figure compares the upper wing surface of the free-air, m1.00 and m1.20 cases. The skin-friction pattern and the
  intermittency look the same in all three: the boundary layer is laminar (γ ≈ 0) over almost the whole surface and only
  the leading edge shows a turbulent rim. I did not plot surface pressure, because the free-air and tunnel cases have
  different pressure datums, so their absolute pressures are not comparable.
* **Pitching moment** varies irregularly (−0.009 to −0.038) and is small in absolute terms, so I do not interpret it.
* **Free-air re-run.** I re-ran the free-air case from scratch (1200 iterations, 4 cores) after the sweep. It
  reproduced the earlier 750-iteration result to 0.3 % in C_L and C_D, which supports the convergence of that case.

### 9. Limitations and assumptions

* **No experimental validation.** I have no wind-tunnel data for this model. The lift trend agrees in direction
  with classical blockage theory, but the absolute numbers are CFD predictions.
* **No mesh-independence study.** I compared two resolutions (the superseded first sweep and the final one) and
  they differed by up to 18 % in drag at the smallest model, so absolute C_D values carry a mesh uncertainty of
  that order. Trends are more reliable than single values.
* **Near-wall resolution is uneven.** On the wing, the median y⁺ is about 1.7 and 5 % of the faces exceed 25
  (maximum about 125) near the leading edge, the tip and the root junction, where the prism layers thin out.
  Layer coverage on the model is 80–88 %. The tunnel walls reach only 33–46 % coverage and use wall functions.
* **Residuals did not converge to 10⁻⁶.** Forces were steady over the last 150 iterations (standard deviation
  0.05–0.2 of a percent of C_L at most cases, larger at the biggest model), but I treat the results as converged in
  the engineering sense and not to machine tolerance. The field-based metrics (intermittency, separation, tip
  loading) come from the last field write at iteration 1000, while the forces are averaged over iterations
  1050 to 1200.
* **Steady RANS.** No unsteady or separated-flow physics beyond what the model captures in a steady solution.
* **Free-air reference is not a perfect free field.** It is a 2.4 m duct with slip walls (blockage about 0.1 %),
  and its freestream turbulence is matched to the tunnel at the model nose only.
* **One angle of attack, one Reynolds number, one geometry.** Do not extrapolate.
* **Half model on a symmetry plane.** The tunnel width is not mirrored in the CFD, so only the y ≥ 0 half of the
  wall interference is represented, which is exact for a symmetric flow.
* **First-order wall-correction estimates** in `analysis/blockage.py` use round chart values (K₁, τ₁, δ) and are
  screening numbers only.
* **Incompressible flow** at Mach 0.146.

## Part 2: 2D aerofoil study

A follow-on study of the NACA 2412 section alone, in 2D, with fully turbulent k-ω SST. It is separate from Part 1:
do not compare absolute values between the two. Full details are in [`airfoil_2d/`](airfoil_2d/README.md).

### Ramped inflow angle

The freestream turns from 0 to 16 deg, slowly (reduced rate k = 0.01) and four times faster (k = 0.04). Up to
about 8 deg the ramps give less lift and more drag than the steady polar, and stall is delayed.
([Details](airfoil_2d/inflow_ramp/README.md), [MP4](airfoil_2d/inflow_ramp/results/ramp_flow.mp4))

![Flow speed, lift and drag during a slow and a fast ramp](airfoil_2d/inflow_ramp/results/ramp_flow.gif)

![Ramp against quasi-steady values](airfoil_2d/inflow_ramp/results/ramp_vs_quasisteady.png)

### Vortex shedding and spectra

With the inflow held at 16 deg, vortices roll up behind the trailing edge (St about 1.9, fast ramp shown).
([Details](airfoil_2d/spectral_analysis/README.md), [MP4](airfoil_2d/inflow_ramp/results/hold_vorticity.mp4))

![Vorticity behind the section with the inflow held at 16 deg](airfoil_2d/inflow_ramp/results/hold_vorticity.gif)

![Filtered force histories and spectra](airfoil_2d/spectral_analysis/results/filtered_and_psd.png)

### Tunnel walls

Steady runs between walls and in a near-open domain: the walls add 2.5 to 3.6 % lift, and a classical blockage
correction (formulas not checked against the sources) leaves 1.5 to 2.4 %.
([Details](airfoil_2d/wall_interference/README.md))

![Wall interference and correction](airfoil_2d/wall_interference/results/blockage_comparison.png)

### Verification and limits

On the NASA NACA 0012 case, lift on the medium mesh is within about 5 % of the reference and drag is uncertain by
about 20 % ([details](airfoil_2d/verification/README.md)). There is no experimental comparison, and mesh error is
not part of the uncertainty budget.

## Repository layout

```
geometry/
  params.py            single source of truth: tunnel, model and flow parameters
  make_geometry.py     writes tunnel.stl and model.stl (watertight, checked), pure Python
analysis/
  plot_flow.py         force convergence and wing-surface figures (10, 11)
  blockage.py          blockage, Re/Mach, boundary-layer growth, first-order wall corrections
  render_views.py      geometry figures (docs/images/01 to 07)
  plot_results.py      calibration and results figures and tables (docs/images/08, 09; results/*.csv)
  style.py             shared palette and figure header/footer
baseline/              first, fully turbulent case (k-omega SST with wall functions), run on 4 cores
sweep/
  build_case.py        builds one complete OpenFOAM case for a model scale (or free air)
  driver.py            run queue: meshing and solving overlap within 6 cores, upwind start-up
  extract.py           force coefficients and wing-surface metrics -> metrics.json
  make_empty.py        empty-tunnel and empty free-air-duct calibration cases
  run_empty.sh         solves a calibration case with the same start-up procedure
  render_video.py      the sweep video
  turb_cal.json        measured turbulence and empty-tunnel speed ratio used by the builders
results/               small result files: metrics, calibration profiles, baseline, video
docs/images/           figures
airfoil_2d/            2D aerofoil study: unsteady inflow, wall effects, uncertainty (own README)
```

Raw OpenFOAM case directories (`sweep/cases/`, several GB) are generated output and are not part of the
repository.

## Reproducing Part 1

Requirements: OpenFOAM v2606 (ESI), Python 3.10+, and for the figures `pip install -r requirements.txt`.
Resources I used: 6 cores and 7 GB of RAM, so only one mesh and one solve run at a time.

```bash
python3 geometry/make_geometry.py                 # STL files in geometry/stl
python3 analysis/blockage.py                       # design checks, results/blockage_m1.json
cd sweep
python3 make_empty.py cases_cal/empty_tunnel       # calibration; then ./run_empty.sh cases_cal/empty_tunnel
python3 build_case.py cases/m1.00 1.0              # one case; ./cases/m1.00/run.sh all
python3 build_case.py cases/free 1.0 freeair       # free-air reference
python3 driver.py                                  # the other four model scales
cd .. && python3 analysis/plot_results.py && python3 analysis/plot_flow.py && python3 sweep/render_video.py
```

The baseline case is run separately with `cd baseline && ./Allrun`. I did not re-run it after reorganising the
repository, so treat its scripts as lightly tested.

Part 2 has its own run commands in each folder under [`airfoil_2d/`](airfoil_2d/README.md).

## References

* Barlow, J. B., Rae, W. H., Pope, A. (1999). *Low-Speed Wind Tunnel Testing*, 3rd ed., Wiley.
* Ewald, B. F. R. (ed.) (1998). *Wind Tunnel Wall Corrections*, AGARDograph 336.
* Maskell, E. C. (1963). *A theory of the blockage effects on bluff bodies and stalled wings in a closed wind tunnel*, ARC R&M 3400.
* Menter, F. R. (1994). Two-equation eddy-viscosity turbulence models for engineering applications, *AIAA Journal* 32(8).
* Langtry, R. B., Menter, F. R. (2009). Correlation-based transition modeling for unstructured parallelized CFD codes, *AIAA Journal* 47(12).
