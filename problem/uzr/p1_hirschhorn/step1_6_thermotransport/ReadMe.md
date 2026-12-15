# Step1_6 — Thermotransport under the prescribed radial temperature

This step adds thermal migration to Step1_5's two-energy KKS model. At 284 EFPD,
the center Zr atom fraction increases from 0.21762 to 0.25650. The calculated Zr
minimum is 0.02694 at 805.07 µm, whereas the digitized Hirschhorn Fig. 3 prediction
has a minimum of 0.09416 at 980.96 µm. The calculation therefore has a substantially
deeper minimum at a smaller radius. These are reported differences, without
reproduction thresholds or a success verdict.

![Composition, phases, prescribed temperature and flux](results/comparison.png)

The [PDF figure](results/comparison.pdf), [numerical summary](results/summary.json)
and [comparison table](results/paper_comparison.csv) contain the corresponding
results. The reference curve is the paper's calculated profile; the black stars
in its original figure are experimental measurements and are not used as that curve.

## 1. Purpose and changes from Step1_5

Step1_2 supplied gamma diffusion coefficients. A multiphase calculation under a
temperature gradient additionally needs alpha/beta kinetics and heats of transport:
diffusion coefficients alone do not specify the direction or magnitude of the
thermal flux. Step1_6 introduces that flux while retaining Step1_5's free energies,
chemical mobility, temperature reconstruction, initial fields and duration. Its
purpose is to isolate the effect of thermal migration before Step1_7 solves heat
conduction and introduces a changing temperature history.

The conserved field `c` is the Zr atom fraction, and `phi` is the gamma order
parameter. Alpha and beta share the same KKS energy/composition field; a smooth
temperature switch distinguishes their kinetic contributions. The model has two
KKS phase concentrations, `c_alpha_beta` and `c_gamma`, not three independent
phase fields. All four published optimization modifiers remain 1.

## 2. Sources, original data and their use

| Source | Data or equations used | Why needed and how used |
| --- | --- | --- |
| [Hirschhorn 2019, §2.1](../../../../doc/paper_Hirschhorn_2019#page=4), Eqs. 13–17 | Phase-weighted mobilities, alpha/beta diffusivity parameters and heats of transport | Defines the thermal contribution added in this step. Its original signs and the adopted interpretation are distinguished below. |
| [Li 2010, Table 2](../../../../doc/paper_Li_2010), cited by Hirschhorn as Ref. 37 | Composition- and temperature-dependent U and Zr atomic mobilities in bcc gamma | Supplies the two gamma mobilities used in both chemical and thermal fluxes. The numerical table is reproduced below and evaluated using Step1_2's checked implementation. |
| [Mohanty 2011, Eq. 3 and §2](../../../../doc/paper_Mohanty_2011#page=2), Hirschhorn Ref. 34 | Opposite-signed atomic heats and the subtraction between the two species contributions | Hirschhorn explicitly uses Mohanty's averages. Plan.md adopts Mohanty's subtraction form for the gamma thermal mobility because Hirschhorn's printed plus sign conflicts with the stated transport behavior under the adopted convention. This remains an interpretation to investigate. |
| Hirschhorn 2019 Fig. 3, [PDF page 6](../../../../doc/paper_Hirschhorn_2019#page=6) | Original temperature pixels, phase curves, and solid black Zr prediction | Supplies the prescribed temperature and independent full-model comparison curves. It includes heat conduction and temperature evolution absent here. |
| [Step1_5](../step1_5_kks_prescribed_T/ReadMe.md), using Step1_1's thermodynamics | Simplified energies, local KKS initialization, 1/5 chemical-mobility factor and existing numerical result | Keeps the preceding model fixed so the added thermal flux can be isolated. Its final profile is read for the zero-flux control and baseline differences. |
| [Jung 2025](../../../../doc/paper_Jung_2025), quoting Hofman's DP-81 irradiation | 284 EFPD | Hirschhorn does not report its simulated duration. As in Step1_5, 284 days is an explicit time assumption, not a fitted value or a duration asserted to be Hirschhorn's. |

Hirschhorn's alpha/beta parameters are:

| Parameter | Alpha | Beta | Original units and source |
| --- | --- | --- | --- |
| $\widetilde D_0^i$ | $2.0\times10^{-7}$ | $5.7\times10^{-5}$ | m²/s; Eq. 14 and its following text, attributed to Hofman |
| $Q_i$ | 170000 | 180000 | J/mol; same paragraph |
| $\widetilde Q_i^*$ | 200000 | 450000 | J/mol; text following Eq. 16, taken from earlier fitted Kim/Galloway values; Hirschhorn treats them as uncertain |

Mohanty reports the mean atomic heats as $+2.5\times10^{-20}\,\mathrm{J}$ for U
and $-17.5\times10^{-20}\,\mathrm{J}$ for Zr. Multiplication by Avogadro's constant
gives 15055.3519 and −105387.4633 J/mol. This step retains the rounded values
15060 and −105400 J/mol already used in Step1_2 and Plan.md, so the new step does
not change the preceding parameter convention. These are not newly fitted heats.

For Li's gamma model, let $c_\gamma$ be the Zr atom fraction and $x=1-2c_\gamma$.
The signed mobility parameters include the activation and prefactor terms:

$$

Q_i^{\mathrm{mob}}=(1-c_\gamma)Q_i^U+c_\gamma Q_i^{\mathrm{Zr}}
+c_\gamma(1-c_\gamma)\sum_{j=0}^{3}{}^jQ_i^{U,\mathrm{Zr}}x^j,
\qquad
\beta_i=\frac{\exp(Q_i^{\mathrm{mob}}/(RT))}{RT}.

$$

| Li Table 2 coefficient, J/mol | U species | Zr species |
| --- | --- | --- |
| $Q_i^U$ | $-107943.2-135.2T$ | $-68383.1-206.3T$ |
| $Q_i^{\mathrm{Zr}}$ | $RT\ln[3.6\times10^{-5}e^{-242400/(RT)}+5.3\times10^{-10}e^{-82300/(RT)}]$ | $RT\ln[3.2\times10^{-7}e^{-167746/(RT)}+1.14\times10^{-10}e^{-73741/(RT)}]$ |
| ${}^0Q_i^{U,\mathrm{Zr}}$ | $-23537.87-54.27T$ | $-277639.59+166T$ |
| ${}^1Q_i^{U,\mathrm{Zr}}$ | $312070.48-176.99T$ | $-81672.40+23.04T$ |
| ${}^2Q_i^{U,\mathrm{Zr}}$ | $-252306.31+187.94T$ | $-42148.42+36.49T$ |
| ${}^3Q_i^{U,\mathrm{Zr}}$ | 6979.57 | 735973.01 |

Here $R=8.31446261815324\,\mathrm{J/(mol\,K)}$, $T$ is in kelvin and
$\beta_i$ has units $\mathrm{m^2\,mol/(J\,s)}$. The corresponding tracer
coefficient is $D_i^*=RT\beta_i$. It is distinct from the alloy chemical mobility
and from the interdiffusion coefficient; the latter also depends on thermodynamic
curvature. Step1_2's extended source-curve comparison remains separate pending work.
The checks performed here verify the implemented materials over this step's
900.15–979.50 K temperature range, not new experimental validation of Li's assessment.

## 3. Implemented equations and sign choices

PALM's flux and conservation equation are:

$$

\mathbf J=\mathbf J_c+\mathbf J_T=-M_c\nabla w+\frac{M_T}{T}\nabla T,
\qquad
\frac{\partial c}{\partial t}=-\nabla\cdot\mathbf J.

$$

The coordinate increases from the hot center toward the cold surface. Thus
$\partial T/\partial r<0$ and a positive $M_T$ produces an inward thermal flux.
`ADThermalMigration` contributes the weak residual
$-\int_\Omega(M_T/T)\,\nabla T\cdot\nabla\psi\,\mathrm dV$ to the `w` equation.
The assembled natural boundary condition is zero **total** flux; it does not
set the chemical and thermal contributions separately to zero.

The phase weights and original chemical mobilities are:

$$

h=\phi^3(6\phi^2-15\phi+10),\qquad
h_{\alpha\beta}=\frac12\left[1+\tanh\left(\frac{T-935.15}{2}\right)\right],
\qquad
M_c^i=\frac{c_{\alpha\beta}V_m}{RT}\widetilde D_0^i e^{-Q_i/(RT)},
\quad i=\alpha,\beta.

$$

$$

M_c^\gamma=V_m c_\gamma(1-c_\gamma)
\left[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}\right],
\qquad
M_c=\frac{(1-h)[(1-h_{\alpha\beta})M_c^\alpha+h_{\alpha\beta}M_c^\beta]+hM_c^\gamma}{5}.

$$

The inherited molar volume is $V_m=1.249\times10^{-5}\,\mathrm{m^3/mol}$.
The chemical mobility has units $\mathrm{m^5/(J\,s)}$, because `w` is an energy-density
derivative in J/m³. Hirschhorn divides chemical mobility by approximately five
to compensate for its simplified energies; this implementation retains exactly 5.

Hirschhorn prints the following thermal expressions in Eqs. 16 and 17:

$$

M_{T,\mathrm{printed}}^i=\frac{\widetilde Q_i^*c_{\alpha\beta}}{RT}
\widetilde D_0^i e^{-Q_i/(RT)},
\qquad
M_{T,\mathrm{printed}}^\gamma=c_\gamma(1-c_\gamma)
\left[\widetilde Q_U^*\beta_U+\widetilde Q_{\mathrm{Zr}}^*\beta_{\mathrm{Zr}}\right].

$$

This implementation follows Plan.md's explicit interpretation:

$$

M_T^i=-\frac{\widetilde Q_i^*c_{\alpha\beta}}{RT}
\widetilde D_0^i e^{-Q_i/(RT)},\quad i=\alpha,\beta,
\qquad
M_T^\gamma=c_\gamma(1-c_\gamma)
\left[\beta_U\widetilde Q_U^*-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^*\right].

$$

$$

M_T=\texttt{thermal\_scale}\,
\left\{(1-h)[(1-h_{\alpha\beta})M_T^\alpha+h_{\alpha\beta}M_T^\beta]+hM_T^\gamma\right\}.

$$

`thermal_scale` is 1 in the main calculation and 0 in the control. No factor 1/5
is applied to thermal mobility. Its units are m²/s, giving both flux contributions
units of m/s. The alpha/beta sign makes a positive heat drive Zr toward the cold
side under PALM's convention. The gamma bracket is Mohanty's subtraction; with
the adopted positive U and negative Zr heats it is positive and drives Zr inward.
Changing the plus to a minus is an explicit model interpretation, not merely
an algebraic unit conversion or a claim to reproduce Hirschhorn's printed Eq. 17
literally. Plan.md records the supporting qualitative evidence: opposite transport
directions in the gamma and beta/gamma regions and the negative effective gamma
heat reported in the paper. Step1_8 must still examine its quantitative Fig. 7b
comparison after the published modifiers are introduced.

## 4. Temperature and reference-curve extraction

The original 1033 × 762 Fig. 3 raster is extracted directly from the local PDF.
The retained [source image](reference/hirschhorn_fig3.png),
[overlay](reference/digitization_overlay.png), original pixel coordinates and
calibration JSON files make the extraction inspectable. No simulation output
enters the image extraction or the source-coordinate guides.

Radial tick centers at pixels 141, 316.5, 493, 668.5 and 844.5 represent 0, 500,
1000, 1500 and 2000 µm. Fraction tick centers 15.5, 124, 232, 340.5, 448.5 and
556 represent 1, 0.8, 0.6, 0.4, 0.2 and 0. The fitted conversions are:

$$

r_{\mathrm{\mu m}}=2.842522324061767\,p_x-400.5107490652318,
\qquad
c=1.0291529216315611-0.001849646099498611\,p_y.

$$

The solid black Zr prediction is traced in a corridor around manually read source
coordinates stored in `reference/zr_curve_guides.csv`. Only actual dark pixels
are retained. Star overlaps and ambiguous ink are excluded and listed in
`zr_curve_exclusions.csv`. The steep, unobscured dip allows wider vertical ink
than the nearly horizontal portions. The result is 612 retained columns spanning
5.97–2129.33 µm. The largest gap is 76.75 µm; the plotted line and scalar readings
interpolate across such gaps, while pointwise differences use only retained
coordinates. No endpoint extrapolation is used for the paper curve. Reading
estimates of 5 µm and 0.01 atom fraction describe graphical uncertainty, not
experimental error bars or acceptance limits. They do not fully quantify
uncertainty inside the occluded intervals.

The phase and temperature extraction retains Step1_5's method. From 498 grey
curve pixel readings, the constrained even-quartic reconstruction is:

$$

T(r)=900.15+74.82323447291938\left[1-\left(\frac{r}{R_0}\right)^2\right]
+4.526984207737838\left[1-\left(\frac{r}{R_0}\right)^4\right],
\qquad R_0=0.002170\,\mathrm m.

$$

It enforces center symmetry and 627 °C at the surface. The center is 979.50022 K;
source-pixel residuals are 0.1707 K RMS and 0.6011 K maximum. Smoothing removes
raster-scale noise before spatial gradients are evaluated; the fit uses only
source temperature pixels. The nodal field is held fixed for the entire run,
so it omits the paper's swelling-related temperature peak and later cooling.

## 5. Geometry, initialization and numerical method

The calculation uses 1000 linear elements on 0–2170 µm with `coord_type = RZ`.
It starts from uniform total Zr fraction 0.22. The preparation module solves
local common tangents, obtains the equilibrium interpolation weight, inverts
$h(\phi)$, and solves the KKS mass-partition/equal-potential constraints at every
node, exactly as in Step1_5. The initial state is freshly prepared rather than
the evolved Step1_5 profile. The latter is used only as a comparison.

The inherited simplified energies and their original coefficient sources are
explained in [Step1_5's thermodynamic section](../step1_5_kks_prescribed_T/ReadMe.md).
No thermodynamic coefficient changes here. Interface parameters are 500 µm width,
0.5 J/m² energy, $W=6000\,\mathrm{J/m^3}$,
$\kappa=7.5\times10^{-4}\,\mathrm{J/m}$ and
$L=2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$.

Time integration is BDF2 with monolithic Newton, MUMPS LU, an adaptive initial
step of 10 s and maximum step 100000 s. The end time is 24537600 s = 284 EFPD.
The refinement uses 2000 elements, initial 5 s and maximum 50000 s. Solver
relative/absolute tolerances remain `1e-9`/`1e-11`; these control numerical
solution accuracy and are not criteria for matching the paper.

The kinetic materials reside in `inputs/kinetics.i`, shared by the PDE and the
uniform one-element probes in `inputs/material_check.i`. A separate Python
evaluator uses Step1_2's gamma mobility implementation. At six states spanning
900.15–979.50 K, including both sides and the center of the alpha/beta switch,
48 MOOSE/Python material values differ by at most `9.22e-15` relatively.
The `1e-12` relative threshold in this check detects implementation errors only.

## 6. Results and limitations

All composition values below are Zr atom fractions. Differences are calculated
minus paper values, using the retained source coordinates.

| Quantity | Fig. 3 prediction | Step1_6 | Signed difference |
| --- | --- | --- | --- |
| Zr fraction at 500 µm | 0.257850 | 0.254790 | −0.003060 |
| Zr fraction at 1250 µm | 0.201436 | 0.212871 | +0.011435 |
| Zr fraction at 1900 µm | 0.220858 | 0.219451 | −0.001407 |
| Profile minimum | 0.094157 | 0.026938 | −0.067218 |
| Position of minimum (µm) | 980.955 | 805.070 | −175.885 |
| $\phi=0.75\text{ marker position }(\mathrm{\mu m})$ | 950.768 | 780.532 | −170.237 |
| Alpha/beta equal-fraction position (µm) | 1640.473 | 1642.443 | +1.971 |
| $\phi\text{ at }1250\,\mathrm{\mu m}$ | 0.458537 | 0.456768 | −0.001769 |
| $\phi\text{ at }1900\,\mathrm{\mu m}$ | 0.416920 | 0.411364 | −0.005556 |

The minimum is searched over each available profile, not within a window around
the expected source dip; restricting the search to that window would conceal
the displaced calculated minimum. Its model position is a mesh-node location,
while the source position is a retained pixel coordinate. The full source-curve
RMS difference is 0.03984 and the maximum absolute difference is 0.22522 across
612 retained locations. These differences describe the curves without a verdict.

Fixed radial bands show the change from Step1_5. The averages use radial weight
$r$ and are descriptive spatial regions, not fitted phase boundaries:

| Radial band (µm) | Step1_5 mean Zr | Step1_6 mean Zr | Change |
| --- | --- | --- | --- |
| 0–750 | 0.217933 | 0.254566 | +0.036633 |
| 1150–1500 | 0.219533 | 0.214046 | −0.005486 |
| 1800–2170 | 0.219846 | 0.218765 | −0.001081 |

The band changes show inward enrichment and middle-region depletion. The outer
band mean changes little, but the surface value drops to 0.16193 in a narrow
boundary region; the mean should not be read as an unchanged entire outer
profile. The total no-flux condition can require a chemical gradient opposing
the thermal flux at the surface.

The final thermal fluxes at 500, 1250 and 1900 µm are respectively
$-3.416\times10^{-13}$, $+1.185\times10^{-13}$ and
$-1.523\times10^{-14}\,\mathrm{m/s}$, with outward positive. At 1900 µm the
remaining gamma contribution outweighs the outward alpha contribution. Phase
thermal signs alone therefore do not determine the sign of the mixed flux.
`flux_profile.csv` retains the chemical, three weighted thermal, and total
contributions at two Gauss points per element. Spatial derivatives are those
of the linear finite-element fields, not smoothed derivatives of a nodal plot.

The maximum relative mass change is `5.55e-15`; temperature is unchanged. The
largest normalized assembled KKS residual is `1.01e-14`. Nodal mass-partition
and potential discrepancies are `3.13e-4` and 1.488 J/mol respectively. They are
reported separately because the KKS constraints are enforced in weak form.
No clipping is applied to the reported solution.

The zero-thermal-flux run gives exactly the same saved concentration and phase
profiles as Step1_5: maximum differences are both zero. This verifies the
transition between the steps; it does not establish agreement with the paper.
The control figure is in `results/zero_thermal/control_comparison.png`.

| Refinement diagnostic | Change from 1000 to 2000 elements, with time-step limits halved |
| --- | --- |
| Center Zr | $+4.70\times10^{-5}$ |
| Minimum Zr | $+1.24\times10^{-4}$ |
| Minimum position | +1.085 µm, one refined element |
| Gamma marker | +0.00706 µm |
| Maximum concentration difference at coarse nodes | $7.67\times10^{-4}\text{ (at the surface)}$ |
| Maximum phase-field difference at coarse nodes | $1.09\times10^{-3}$ |

These changes are much smaller than the minimum-depth and marker-position
differences from Fig. 3. This single combined refinement does not establish a
formal convergence order, but it does not explain the large source discrepancy.
The fixed temperature history, unreported simulated duration, inherited
thermodynamic approximations and adopted thermal-mobility interpretation remain
limitations. No parameter was adjusted to improve agreement. The present result
alone does not identify which assumption accounts for the full discrepancy.

Plan.md is updated with the implementation, extracted values and observed
limitations. Its previous approximate 990 µm source dip is replaced by the
retained-coordinate value. No reproduction-success criteria are added.

## 7. Workflow and outputs

From this step directory, use the built PALM executable in `moose` for solver
runs. Use `analysis` to extract the reference and process the completed runs.

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --zero-thermal --refine
conda run --no-capture-output -n analysis python -B scripts/analyze.py --zero-thermal --refine
conda run --no-capture-output -n analysis python -B scripts/plot.py --zero-thermal --refine
```

The saved `reference/` data can be reused, so ordinary reruns need not repeat
extraction. Omit both flags for the main case alone. To regenerate figures from
existing analysis, run only `scripts/plot.py`; no solver or extraction runs.
Material probes and numerical tests are independent:

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --materials-only
conda run --no-capture-output -n analysis python -B scripts/analyze.py --materials-only
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -p 'test_*.py'
```

Missing/incomplete outputs, failed numerical solves and implementation-regression
errors produce an error exit. Differences from the publication do not.
The current seven tests cover completed-output selection and flux-direction/zero
limits. Execution logs, final Exodus output, raw history/profile CSVs, initial
fields, flux tables and analysis remain inside this step. Reference formulas and
original data stay in `reference/`, `inputs/` and this ReadMe. Existing Steps1_1,
1_2 and 1_5 are read-only dependencies; their programs are not run or modified.

## 8. Scripts: purpose and usage

Run from this step directory. Use `moose` for solver preparation and execution.
Use `analysis` with NumPy, Pillow and Matplotlib for extraction, analysis,
plotting and tests. Extraction also needs the local PDF and `pdftocairo`.
The final three columns distinguish inputs, outputs and invocation. Library-only
helpers do not run simulations or write analysis files when imported.

| Script/module | Purpose and inputs | Outputs or side effects | Usage |
| --- | --- | --- | --- |
| `scripts/digitize.py` | Extract the local Hirschhorn PDF raster, source phase/Zr curves and temperature pixels; fit the prescribed temperature | Original image, coordinate CSVs, guides, exclusions and calibration/reconstruction JSON in `reference/`; no figures or simulation | `conda run --no-capture-output -n analysis python -B scripts/digitize.py` |
| `scripts/thermodynamics.py` | Evaluate inherited energies and common tangents; solve initial KKS partition from the reference temperature | `initial_conditions.csv`, `initial_equilibrium.csv`, `initialization.json` under `results/`; `prepare(nx, output)` is called by execution; `energy` and `equilibrium` are used by diagnostics/analysis | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py` prepares the baseline only |
| `scripts/run.py` | Prepare initial fields and execute `step1_6.i`; optionally execute shared-material probes | Raw solver outputs, case settings, command records and logs; optional `zero_thermal/`, `refinement/` or `material_checks/`; no extraction, analysis or plotting | `conda run --no-capture-output -n moose python -B scripts/run.py`; add `--zero-thermal --refine` for the two extra cases, or `--materials-only` for probes only |
| `scripts/kinetics.py` | Library: `evaluate(ca,cg,phi,T,thermal_scale)` evaluates SI mobilities using Step1_2; `flux_table(data,thermal_scale)` computes FE Gauss-point fluxes | Returns arrays/dictionaries to `analyze.py` and tests; no files | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.22,1,975))"` |
| `scripts/diagnostics.py` | Library: load finite, completed profiles, check mesh consistency and reassemble weak KKS residuals | `read(path)`, `load_completed(directory)`, `crossing(...)`, `kks_checks(data)` return data to `analyze.py` and tests; no files | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import load_completed; print(load_completed('results')[3])"` |
| `scripts/analyze.py` | Compare completed cases with source curves and Step1_5; evaluate fluxes, mass/KKS residuals, band changes and refinement; compare material probes when requested | Per-case final/flux profiles, source differences, band tables and `summary.json`; refinement or probe comparison tables/JSON | `conda run --no-capture-output -n analysis python -B scripts/analyze.py`; add `--zero-thermal --refine` for extra cases, or `--materials-only` for probe checks only |
| `scripts/plot.py` | Read saved analysis/reference tables and original source image | Result PNG/PDF comparison figures, optional control/refinement figures, and source overlay; no analysis, extraction or execution | `conda run --no-capture-output -n analysis python -B scripts/plot.py`; add `--zero-thermal --refine`, or `--reference-only` to draw only the extraction overlay |
| `tests/test_diagnostics.py` | Test incomplete/missing/stale/mismatched outputs and thermal-flux directions and zero limits | Unittest report; temporary fixtures are removed | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -p 'test_*.py'` |
