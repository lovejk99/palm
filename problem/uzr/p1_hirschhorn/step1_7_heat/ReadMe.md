# Step 1.7 — Coupled heat conduction and U–Zr redistribution

This step replaces Step1_6's prescribed temperature with a calculated temperature.
The fuel begins at uniform Zr atom fraction 0.22. Its composition, phase fields,
and temperature then evolve together to 3.6 at.% burnup over the assumed 284
effective full-power days (EFPD). All optimization modifiers remain 1.

The calculated center temperature reaches 740.87 °C at 0.75 at.% burnup and ends
at 706.77 °C. The final Zr minimum is 0.12046 at 850.64 µm; the digitized
pre-optimization source curve has a minimum of 0.09416 at 980.96 µm. These are
reported results and discrepancies, without a reproduction-success threshold.

## 1. Why this step needs additional data

The gamma diffusion coefficients were already supplied in Step1_2 and are
unchanged here. Diffusion coefficients alone do not specify the temperature
gradient driving thermotransport. Hirschhorn's fuel calculation also lets
composition change thermal conductivity and local fission heating. Step1_7 adds
those two dependencies and the prescribed burnup correction to conductivity.
It does not fit another gamma diffusion coefficient.

The intended output is a reproducible, unoptimized coupled baseline for
Step1_8, where the published optimization modifiers can be introduced. The
saved data also show how the temperature history changes redistribution
relative to Step1_6. Both cases start from fresh fuel; Step1_7 does not restart
from Step1_6's already evolved final state.

| Source and exact location | Original information obtained | Why it is used here |
| --- | --- | --- |
| [Hirschhorn 2019](../../../../doc/paper_Hirschhorn_2019), `2.2, PDF pp. 4–5 / journal pp. 146–147 | DP-81 geometry, surface temperature, burnup, conductivity-factor knots, and power reduction of 1% per at.% burnup | Defines the fuel conditions and irradiation correction in the target model |
| [Kim 2014](../../../../doc/paper_Kim_2014), Eqs. 1–2 and 13–14, PDF pp. 2 and 4 / journal pp. 273 and 275 | The four conductivity formulas printed below; Eq. 13 explicitly uses Zr **weight fraction** | Hirschhorn cites this paper as reference 46 for fresh-fuel conductivity |
| [Galloway 2015](../../../../doc/paper_Galloway_2015), Fig. 12, PDF/journal p. 9 | Printed fit: power fraction = 1.248345 − 1.128840 × Zr atom fraction | Hirschhorn cites this paper as reference 16 for radial power redistribution; this is a published fit to MCNP calculations |
| Hirschhorn Fig. 3, PDF p. 6 / journal p. 148 | Full unoptimized Zr, phase, and temperature curves | Direct comparison with this step's final profiles |
| Hirschhorn Fig. 6, PDF p. 8 / journal p. 150 | Four complete temperature curves at 0, 0.75, 1.5, and 3.6 at.% burnup | Temperature-history context; **Fig. 6 uses optimized parameters**, whereas this step retains unit modifiers |

The manually transcribed coefficients, locations, source-PDF SHA-256 hashes,
and adopted assumptions are stored in [reference/heat_sources.json](reference/heat_sources.json).
The published fits are implemented independently in `scripts/heat.py` and
`inputs/heat_materials.i`. They are not inferred from the target temperature curves.

## 2. Equations, original coefficients, and units

### Heat balance and composition conversion

At each redistribution time step, solve the quasi-steady radial heat equation:

$$

0=\frac{1}{r}\frac{\partial}{\partial r}
\left(r\,k(T,c,B)\frac{\partial T}{\partial r}\right)+\dot q(c,B),
\qquad
\left.\frac{\partial T}{\partial r}\right|_{r=0}=0,
\qquad T(r_0)=900.15\,\mathrm{K}.

$$

Here $r_0=0.002170\,\mathrm{m}$, $c$ is Zr atom fraction, and $B$ is burnup
as a fraction: 0.75 at.% means $B=0.0075$. There is no heat-capacity term.
Quasi-steady heat balance is an explicit implementation choice, consistent
with the existing Plan; no unreported density or heat capacity is fitted.
Thermal startup transients are consequently outside this calculation.

Kim's input is the Zr mass fraction $x$, calculated from the total local
composition, rather than either KKS phase concentration:

$$

x=\frac{cM_{\mathrm{Zr}}}{cM_{\mathrm{Zr}}+(1-c)M_U},
\qquad M_{\mathrm{Zr}}=91.224,\quad M_U=238.02891
\quad [\mathrm{g\,mol^{-1}}].

$$

These molar-mass values are the project's adopted conversion constants.
Using $c$ directly in Kim's mass-fraction formula would change the conductivity.

### Fresh-fuel conductivity: Kim Eqs. 1, 2, 13, 14

Use $T$ in kelvin. All conductivity values below are in
$\mathrm{W\,m^{-1}\,K^{-1}}$:

$$

k_U=21.73+1.591\times10^{-2}T+5.907\times10^{-6}T^2,
\qquad
k_{\mathrm{Zr}}=8.853+7.082\times10^{-3}T+
2.533\times10^{-6}T^2+\frac{2992}{T}.

$$

$$

k_{c,\mathrm{Zr}}=-102.0+200.1x-109.2x^2+
9.435\times10^{-3}T+3.459\times10^{-5}T^2-0.02093xT.

$$

$$

k_{\mathrm{U-Zr}}=
\left(1-\sqrt{1-x}\right)k_{\mathrm{Zr}}+
\sqrt{1-x}\left[(1-x)k_U+xk_{c,\mathrm{Zr}}\right],
\qquad k=k_c(B)\,k_{\mathrm{U-Zr}}.

$$

The negative constant −102.0 and positive $2992/T$ term are retained exactly.
The symbol $k_{c,\mathrm{Zr}}$ is Kim's alloy-correlation term; it is distinct
from Hirschhorn's dimensionless burnup multiplier $k_c(B)$.
Kim states temperature ranges of 255–1173 K for the U correlation and
298–2000 K for the Zr correlation. The present run spans 900.15–1014.02 K.

### Burnup correction and heat generation

Hirschhorn's original conductivity-factor data are:

| Burnup (at.%) | $B$ | $k_c$ | Interpretation |
| --- | --- | --- | --- |
| 0 | 0 | 1.00 | Fresh fuel |
| 0.75 | 0.0075 | 0.50 | Swelling-related minimum |
| 1.50 | 0.0150 | 0.70 | Recovery associated with sodium infiltration |
| Above 1.50 | Above 0.0150 | 0.70 | Constant thereafter |

Interpolation between the first three knots is linear, and the same factor
applies throughout the radius. No spatial porosity model is introduced.

$$

B(t)=0.036\,\frac{t}{24537600\,\mathrm{s}},
\qquad
\dot q=\frac{q'(1-B)}{\pi r_0^2}
\left(1.248345-1.128840c\right),
\qquad q'=24000\,\mathrm{W\,m^{-1}}.

$$

The heat source has units $\mathrm{W\,m^{-3}}$. The factor $(1-B)$ implements
Hirschhorn's stated 1% power reduction per at.% burnup. The printed Galloway
coefficients are used without renormalization.

Two assumptions inherited from the Plan need to remain visible:

- Hirschhorn prints 240 W/m for DP-81. This reproduction uses 240 W/cm =
  24000 W/m, retaining the Plan's interpretation of a unit error. A literal
  240 W/m would give a much smaller temperature rise. This correction is an
  adopted interpretation, not a new measurement.
- Hirschhorn does not give the irradiation duration needed for the transient
  diffusion problem. This calculation retains the Plan's 284 EFPD assumption,
  with burnup linear in time; it does not tune duration to the source profile.

At $c_0=0.22$, the printed power fit equals **1.0000002**, not exactly 1.
Conservation of the RZ mean composition therefore implies:

$$

2\pi\int_0^{r_0}\dot q\,r\,\mathrm dr
=q'(1-B)\left(1.248345-1.128840\langle c\rangle_{\mathrm{RZ}}\right)
=1.0000002\,q'(1-B).

$$

The $2\times10^{-7}$ relative offset is coefficient rounding, not mass loss.
For example, the final integrated source is 23136.0046272 W/m; the expression
without that rounding factor would give 23136 W/m.

### Retained phase and transport model

The five KKS/transport unknowns remain $c,w,\phi,c_{\alpha\beta},c_\gamma$;
$T$ is now a sixth nonlinear unknown. The conserved flux is:

$$

\frac{\partial c}{\partial t}=-\nabla\cdot J,\qquad
J=-M_c\,\nabla w+M_T\,\frac{\nabla T}{T},
\qquad c=(1-h)c_{\alpha\beta}+hc_\gamma,\qquad
h(\phi)=\phi^3(6\phi^2-15\phi+10).

$$

The simplified energies, Li gamma mobilities, chemical-only factor 1/5, and
thermal sign interpretation remain those documented in
[Step1_6](../step1_6_thermotransport/ReadMe.md). The transport heats remain
200000 J/mol for alpha, 450000 J/mol for beta, and the rounded gamma values
15060 J/mol for U and −105400 J/mol for Zr. The alpha/beta subdivision remains
$h_{\alpha\beta}=[1+\tanh((T-935.15)/2)]/2$.
Reported phase curves are
$\eta_\alpha=(1-h_{\alpha\beta})(1-\phi)$,
$\eta_\beta=h_{\alpha\beta}(1-\phi)$, and $\eta_\gamma=\phi$.
The KKS interpolation weight $h(\phi)$ is not substituted for the plotted
gamma order parameter.

The independent energy evaluator now supports 900–1100 K, because the coupled
temperature exceeds Step1_6's former 1000 K reporting limit. It uses Step1_1's
existing piecewise unary functions, including the gamma-U branch above 1049 K:

$$

G_U^\gamma=-4698.365+202.685635T-38.2836T\ln T
\qquad [\mathrm{J\,mol^{-1}}],\quad T\ge1049\,\mathrm{K}.

$$

The current run stays below this branch; tests also check both sides of 955 K
and 1049 K against Step1_1. No thermodynamic coefficient is refitted.

## 3. Initialization and numerical implementation

For uniform initial $c=0.22$, calculate the beginning-of-life temperature
independently using the Kirchhoff integral:

$$

\int_{T_s}^{T(r)}k(\theta,c_0,B=0)\,\mathrm d\theta
=\frac{\dot q(c_0,0)}{4}(r_0^2-r^2).

$$

`scripts/heat.py` integrates the polynomial-plus-reciprocal conductivity
analytically and inverts the integral by bisection. The resulting center
temperature is 959.10000979 K. Local common tangents then supply an equilibrium
phase weight, which is converted to $\phi$; the KKS partition is solved at the
actual total concentration. The initial $\phi$ range is 0.39766–0.48266.
The initial continuum temperature is sampled onto the finite-element mesh;
its small discrete heat residual is reported separately below.

| Setting | Baseline | Refinement |
| --- | --- | --- |
| Radial mesh | 1000 linear elements | 2000 linear elements |
| Radius | 2170 µm | 2170 µm |
| Initial / maximum time step | 10 / 100000 s | 5 / 50000 s |
| Time integration | BDF2, adaptive Newton iterations | Same method |
| Final time | 24537600 s = 284 days | Same duration |
| Nonlinear relative / absolute tolerances | `1e-9` / `1e-11` | Same |
| Linear solve | LU with MUMPS; full coupling | Same |

The time stepper lands exactly at 5112000, 10224000, and 24537600 s, corresponding
to the two conductivity kinks and final burnup. The entire accepted time history
and nodal profiles are retained. The heat equation uses `ADHeatConduction` and
`ADMatHeatSource`, sharing the same material definitions with the heat-only checks.
The center has natural heat-flux symmetry, the surface has fixed temperature,
and the total solute flux and phase-field flux have natural zero-flux conditions.

Temperature dependence is explicitly included in the KKS Jacobian:
`args_a = T` in `KKSSplitCHCRes`,
`args_a = T` and `args_b = T` in `KKSPhaseChemicalPotential`,
and `coupled_variables = T` in `KKSACBulkC`. `KKSACBulkF` also couples both
phase concentrations and temperature. Promoting an auxiliary temperature to
a nonlinear variable without these couplings would omit derivatives.

## 4. Stored source curves and comparison method

The original embedded rasters are extracted from the local PDFs without
rescaling: Fig. 3 is 1033 × 762 pixels, and Fig. 6 is 1777 × 1475 pixels.
The CSV files retain radius, source ordinate, and original pixel coordinates.
Calibration ticks, masks, excluded pixels, source-only guides, and reading
estimates are saved in `reference/`. No simulation output enters extraction.

For Fig. 3, the solid black **model prediction** is extracted separately from
the black experimental stars. There are 612 retained Zr coordinates from
5.97 to 2129.33 µm, with a maximum gap of 76.75 µm. The minimum is taken over
the entire extracted curve. The simulation minimum is likewise taken over
its entire radius; it is not searched only near the source minimum.

For Fig. 6, neutral grey pixels supply all four temperature profiles.
Colored-curve crossings and star overlaps can obscure the grey curve.
The extraction rejects dark-neighbor pixels and isolated ordinate outliers,
and stores rejected coordinates. Curves connect retained points without
extrapolating beyond their coverage. The quoted center readings are medians
of retained pixels within 40 µm of the center, rather than exact values at
$r=0$. The approximate 0.5 K / 5 µm graphical reading estimates describe
raster resolution and tracing; they are not experimental error bars or
acceptance thresholds.

[Fig. 3 extraction overlay](reference/digitization_overlay.png) and
[Fig. 6 extraction overlay](reference/fig6_digitization_overlay.png) expose
which original pixels were retained. Fig. 3's legacy even-quartic temperature
reconstruction is retained in the reference files for traceability; it is
**not** used to prescribe or initialize Step1_7's temperature.

For each retained source coordinate, linear interpolation of the calculated
profile supplies the comparison value. Signed differences are calculated
minus source. Curve RMS differences average over the retained source
coordinates, not over a uniformly weighted radial or volume grid.

## 5. Calculated results

### Temperature history

| Burnup (at.%) | Time (days) | Coupled center (°C) | Fig. 6 reading (°C) | Difference (K) | Frozen-composition center (°C) |
| --- | --- | --- | --- | --- | --- |
| 0 | 0 | 685.950 | 686.183 | −0.233 | 685.950 |
| 0.75 | 59.167 | 740.868 | 737.988 | +2.880 | 741.048 |
| 1.50 | 118.333 | 708.658 | 705.094 | +3.565 | 709.061 |
| 3.60 | 284 | 706.768 | 701.498 | +5.270 | 707.374 |

The frozen-composition values are independent heat solutions with $c=0.22$
held everywhere. They isolate the burnup-dependent conductivity and power
from composition feedback. The Fig. 6 column belongs to the optimized
published calculation; its differences are not a comparison of identical
parameter sets.

![All four temperature profiles](results/temperature_profiles.png)

![Thermal history, conductivity factor, power and center composition](results/thermal_history.png)

The final temperature RMS difference from the **unoptimized Fig. 3** curve is
0.304 K over its extracted source points. The final composition minimum remains
shifted despite this temperature agreement.

### End-of-life composition and phases: Fig. 3

| Quantity | Digitized source | Step1_7 | Calculated − source |
| --- | --- | --- | --- |
| Zr atom fraction at 500 µm | 0.25785 | 0.25682 | −0.00103 |
| Zr atom fraction at 1250 µm | 0.20144 | 0.19499 | −0.00645 |
| Zr atom fraction at 1900 µm | 0.22086 | 0.21929 | −0.00157 |
| Minimum Zr atom fraction | 0.09416 | 0.12046 | +0.02631 |
| Radius of minimum (µm) | 980.96 | 850.64 | −130.32 |
| Radius at $\phi=0.75$ (µm) | 950.77 | 819.05 | −131.71 |

The final center and surface Zr fractions are 0.25993 and 0.16134.
The surface value is retained in the full profile, including its narrow
boundary variation; the source Zr trace ends at 2129.33 µm, so no source
surface value is invented. `paper_comparison.csv` also reports the alpha/beta
crossover and phase values at 1250 and 1900 µm. Every marker crossing is saved;
an absent crossing is reported as unavailable rather than an execution failure.

![Full final comparison with Fig. 3 and Step1_6](results/comparison.png)

The RZ-weighted mean Zr fractions in the fixed bands 0–750, 1150–1500, and
1800–2170 µm are respectively 0.25641, 0.20005, and 0.21919. Relative to
Step1_6, their changes are +0.00185, −0.01400, and +0.00042.
Step1_6 held its final source temperature fixed throughout irradiation;
Step1_7 uses a beginning-of-life temperature followed by the full heating and
cooling history. The comparison therefore includes that changed initial
thermal/phase state as well as subsequent thermal feedback.

![Composition, conductivity and heat source at all four burnups](results/coupling_profiles.png)

### Numerical diagnostics and refinement

The baseline uses 572 accepted steps. Its maximum relative RZ Zr-mass change
is $8.88\times10^{-15}$. The final weak KKS partition, equal-potential, and
potential-definition residuals are $5.07\times10^{-16}$,
$1.09\times10^{-14}$, and $9.64\times10^{-15}$ respectively, with potential
residuals normalized by $RT/V_m$. Nodal interpolation discrepancies are
reported separately: maximum partition discrepancy 0.0001374 and
phase-potential discrepancy 0.09824 J/mol.

At the three nonzero burnup comparison times, the largest free-temperature-node
heat residual divided by total power is $2.29\times10^{-12}$. At initialization
it is $8.33\times10^{-8}$ because the independent continuous solution is sampled
onto linear elements. The final boundary reaction is 23136.0046272 W/m, matching
the integrated heat source to the reported solver precision. A flux estimated
from the last element's temperature slope differs by 0.503%; this is reported
as a boundary-gradient estimate, not substituted for the assembled heat balance.

The maximum history-wide relative power difference from the conserved-composition
identity **including printed coefficient rounding** is $4.22\times10^{-15}$.
The final quadrature-point conductivity range is 21.82–26.27 W/(m K).

The independent heat-only checks use the shared MOOSE conductivity/source
materials. With uniform composition, the maximum temperature-profile
differences from the Kirchhoff solution are 0.0000853, 0.0001622, 0.0001179,
and 0.0001155 K at the four burnups. With constant
$k=25\,\mathrm{W\,m^{-1}\,K^{-1}}$ and
$\dot q=10^9\,\mathrm{W\,m^{-3}}$, the maximum difference from
$T=T_s+\dot q(r_0^2-r^2)/(4k)$ is 0.0000696 K.
These stationary solves use nonlinear relative/absolute controls `1e-9` /
`1e-6`; the absolute control accommodates roundoff in the unscaled assembled
heat residual. It is not a temperature-error threshold.

The 20-element PETSc Jacobian check gives relative Frobenius differences
$8.29\times10^{-8}$ and $1.01\times10^{-7}$ at its two Newton iterates.
It uses `-mat_fd_type ds` so finite-difference perturbations account for
the very different concentration, temperature, and potential scales.
The default norm-based perturbation gave a misleading 0.0164 difference;
the recorded DS comparison checks the same input without changing its equations.

The refined run uses 806 accepted steps and has a maximum relative mass change
of $7.99\times10^{-15}$. The following are refined minus baseline; full-profile
differences interpolate the refined solution onto the baseline nodes:

| Quantity | Baseline | Refined | Difference |
| --- | --- | --- | --- |
| Center Zr fraction | 0.25993325 | 0.25992130 | −0.00001195 |
| Minimum Zr fraction | 0.12046258 | 0.12050503 | +0.00004246 |
| Minimum position (µm) | 850.64 | 850.64 | 0.00 |
| Gamma marker (µm) | 819.05386 | 819.06923 | +0.01536 |
| Final center temperature (°C) | 706.768085 | 706.768104 | +0.000019 |
| Surface Zr fraction | 0.16134493 | 0.16207091 | +0.00072599 |

The largest absolute final-profile differences are 0.000726 in Zr fraction,
0.000735 in $\phi$, and 0.000497 K in temperature. The largest Zr difference
occurs at the surface. This is a combined mesh/time-step refinement; it does
not isolate the two error contributions.

![Baseline and refined final profiles](results/refinement_comparison.png)

Ten automated tests complete without errors; their scope is listed in the
final script reference and their output is saved in `results/tests.log`.

These diagnostics and the automated implementation/data-integrity tests do
not classify agreement with a publication. Remaining limitations include
the assumed duration, adopted thermal-flux signs, unit interpretation for
power, quasi-steady heat balance, spatially uniform conductivity correction,
graphical source precision, and the optimized/unoptimized distinction for
Fig. 6. No modifier or source curve was adjusted to remove the reported differences.

## 6. Changes to Plan.md

The revised [Plan](../../../../doc/Plan.md) records the implemented Step1_7
workflow and results, replaces the rounded Fig. 6 center estimates with stored
curve readings, and requires all four full temperature profiles. It distinguishes
Fig. 3's direct unoptimized comparison from Fig. 6's optimized context.
It also corrects the exact-power statement for the printed fit's $2\times10^{-7}$
rounding offset, and documents fresh-fuel heat initialization, temperature
Jacobian couplings, and the independent heat/refinement checks. These changes
make the plan describe the actual calculation; they do not introduce new
publication-agreement criteria.

## 7. Script reference and reproducible usage

Run the commands from this step directory. Use `moose` for solver preparation
and execution with the built `../../../../palm-opt` and PETSc/MUMPS. Use
`analysis` with NumPy, Pillow and Matplotlib for extraction, analysis, plotting
and tests. Extraction also needs `pdftocairo` and the local source PDFs.
The scripts import the Step 1.1 and 1.2 libraries, and analysis reads the
completed Step 1.6 comparison data.

Normal workflow, with extraction optional when the stored references are present:

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --refine
conda run --no-capture-output -n analysis python -B scripts/analyze.py --refine
conda run --no-capture-output -n analysis python -B scripts/plot.py --refine
```

The runner prepares initial data, executes MOOSE, and requires the saved history
to reach the requested final time even if the solver process returns zero. It does not extract
references, analyze results, or generate figures. Omit `--refine` for the
baseline alone. Every output path is resolved from the script's owning step,
so these programs do not depend on the shell's working directory for file access.

| Maintained program/module | Purpose, inputs, outputs or side effects | Exact command or API from this step |
| --- | --- | --- |
| `scripts/digitize.py` | Reads Hirschhorn's local PDF; writes original PNG/SVG rasters, source-coordinate CSVs, source guides/exclusions, calibration JSON, reference-only Fig. 3 smoothing and extraction provenance in `reference/`. Does not run a solver or plot. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py`; no flags |
| `scripts/heat.py` | Pure numerical library: mass conversion, conductivity, heat source, burnup correction and independent uniform-composition heat solution. Called by `thermodynamics.py`, `analyze.py` and tests. CLI prints four independent center temperatures; no files. | `conda run --no-capture-output -n analysis python -B scripts/heat.py`. API: `from heat import conductivity, power_density, homogeneous_profile`; `conductivity(c, T_K, B)`, `power_density(c, B)`, `homogeneous_profile(r_m, B, c=.22)` |
| `scripts/thermodynamics.py` | Energy derivatives, common tangents and KKS partition. Reads Step1_1's independent evaluator for checks; writes `initial_conditions.csv`, `initial_equilibrium.csv` and `initialization.json`. Called by `run.py`, `kinetics.py`, `diagnostics.py`, `analyze.py` and tests. | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py` prepares the baseline only. API: `prepare(nx=1000, output='results')`; `energy(phase, c, T_K)` returns energy and first two composition derivatives in J/m³. The CLI has no flags. |
| `scripts/run.py` | Prepares fresh initial data, then runs `step1_7.i`. Writes raw CSV profiles/history, Exodus, case metadata, exact command JSON and logs to `results/`; refinement uses `results/refinement/`. Heat checks use `inputs/heat_check.i` and shared `inputs/heat_materials.i`. Jacobian check uses the main input on 20 elements for 10 s. | `conda run --no-capture-output -n moose python -B scripts/run.py --refine`. Separate modes: `--checks-only` or `--jacobian-only`. These modes replace the coupled run; use them separately. |
| `scripts/diagnostics.py` | Library for finite numeric CSV loading, completed-run/time-profile matching, all/first phase crossings, and weak KKS diagnostics. Reads saved data; writes nothing. Called by `analyze.py` and tests. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import load_completed; print(load_completed('results')[3])"`. APIs: `read(path)`, `profile_at_time(directory, history, time_s)`, `crossings(x, y, target)`, `kks_checks(profile)`. |
| `scripts/kinetics.py` | Library importing Step1_2 gamma mobilities read-only. Evaluates inherited mixed chemical/thermal mobilities and fluxes at FE Gauss points; writes nothing. Called by `analyze.py`. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.01,.4,.5,950))"`. APIs: `evaluate(ca, cg, phi, T_K, thermal_scale=1)`, `flux_table(profile, thermal_scale=1)`. |
| `scripts/analyze.py` | Reads completed raw outputs, references, initialization and Step1_6. Writes final/flux profiles, source comparisons, burnup profiles/history, heat balance, zone changes, summary JSON with input hashes, and optional refinement comparisons. Does not run the solver or extract/plot references. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py --refine`; omit flag for baseline. `--checks-only` analyzes the five saved stationary heat checks into `results/heat_checks/comparison.csv` and `summary.json`. |
| `scripts/plot.py` | Reads saved analysis/reference tables and source PNGs. Writes comparison, four-temperature-profile, thermal-history, coupling-profile, and optional refinement PNG/PDF figures; also writes source-pixel overlay PNGs. Does not rerun the solver or extraction. | `conda run --no-capture-output -n analysis python -B scripts/plot.py --refine`; omit flag for baseline. `--reference-only` draws only source overlays. |
| `tests/test_model.py` | Tests pure-component conductivity limits, independent radial heat flux, conserved-composition power identity, energies across temperature branches, missing/invalid data, time/profile mismatch absent/multiple markers, and a zero-exit solver with incomplete output. Temporary files stay under the owning step's `.cache/` and are removed after each test. | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v` |

For any library API above, use `PYTHONPATH=scripts` as in the examples.
The heat checks, Jacobian check and tests are independent of the coupled run:

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --checks-only
conda run --no-capture-output -n analysis python -B scripts/analyze.py --checks-only
conda run --no-capture-output -n moose python -B scripts/run.py --jacobian-only
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v
```

To **regenerate figures from existing analyzed data**, run only:

```bash
conda run --no-capture-output -n analysis python -B scripts/plot.py --refine
```

If only raw MOOSE outputs exist, first run `scripts/analyze.py --refine`.
The input layout is `step1_7.i` plus `inputs/parameters.i` (inherited kinetic
constants), `inputs/kinetics.i` (inherited mobility materials),
`inputs/heat_parameters.i` (thermal constants), `inputs/heat_materials.i`
(shared conductivity/source), and `inputs/heat_check.i` (stationary checks).
Generated data, logs, figures and caches remain inside this step.
