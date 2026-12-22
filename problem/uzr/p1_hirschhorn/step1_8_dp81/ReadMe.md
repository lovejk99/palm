# Step 1.8 — Published DP-81 modifiers

This step applies Hirschhorn's four published optimized modifiers to the
coupled model from Step1_7. The main calculation ends at center Zr atom
fraction **0.44719**, minimum Zr fraction **0.01376**, and center temperature
**701.71 °C**. Its gamma marker is **836.76 µm**, compared with **923.72 µm**
in the digitized Fig. 4. Results and discrepancies are presented without a
reproduction-success threshold.

The main case follows the Plan's interpretation of the gamma modifiers.
A second complete calculation tests the literal chemical-only interpretation
of the printed gamma chemical-mobility modifier. That case gives center Zr
fraction 0.25511, so this distinction has substantial consequences.

## 1. Purpose and sources

No additional gamma diffusion dataset or new fit is needed here. The new
inputs are four numbers already fitted and published by Hirschhorn. Source
curves are needed to inspect the resulting concentration, phase positions,
temperature history and effective gamma transport properties. The final
data provide the DP-81 baseline for later DP-11 and porosity calculations.

| Source | Original data obtained | Intended use |
| --- | --- | --- |
| [Hirschhorn 2019](../../../../doc/paper_Hirschhorn_2019), Table 2, PDF p. 7 / journal p. 149 | Four dimensionless modifiers, with printed labels reproduced below | Apply the published optimization results without refitting |
| Same paper, Fig. 4, PDF p. 7 | Full Zr, alpha, beta, gamma and temperature curves; 130 resolved experimental star centers | Compare the optimized prediction and graphical DP-81 PIE data separately |
| Fig. 6, PDF p. 8 / journal p. 150 | Four temperature curves and near-center Zr readings at 0, 0.75, 1.5 and 3.6 at.% burnup | Examine evolution throughout irradiation |
| Eqs. 20–21 and all four panels of Fig. 7, PDF p. 9 / journal p. 151 | Effective gamma diffusivity, heat of transport and their radial-average histories | Examine modifier, sign and averaging interpretations |
| [Step1_2](../step1_2_gamma_kinetics/ReadMe.md) and [Step1_7](../step1_7_heat/ReadMe.md) | Li gamma mobilities, simplified energies, heat model and initialization | Retained numerical inputs; only the stated kinetic multipliers change |

Hirschhorn describes the PIE data as graphically captured from Hofman 1996.
The microprobe measurements averaged approximately 40 × 40 µm regions.
The stars extracted here are a **resolved graphical subset**, not the original
measurement files. Pointwise radial comparisons do not account for the finite
sampling area or azimuthal scatter.

[reference/modifiers.json](reference/modifiers.json) is the retained manual
Table 2 transcription. It stores the printed labels, values, interpretation choices, equation conventions and source PDF
hash. [reference/heat_sources.json](reference/heat_sources.json) preserves the
inherited Kim/Galloway/Hirschhorn thermal-data provenance.

## 2. Original modifiers and implemented formulas

| Printed Table 2 label | Value | Main-case implementation | MOOSE parameter |
| --- | --- | --- | --- |
| $\widetilde D_0^\beta$ | 2.722 | Multiplies beta diffusivity in both mobilities | `s_D_beta_value` |
| $M_c^\gamma$ | 9.981 | Multiplies both gamma atomic mobilities, hence both gamma mobilities | `s_gamma_value` |
| $\widetilde Q_\beta^*$ | 0.617 | Multiplies beta heat of transport | `s_Q_beta_value` |
| $M_T^\gamma$ | 1.395 | Multiplies gamma thermal mobility after shared atomic-mobility scaling | `s_Q_gamma_value` |

The second row is an explicit interpretation inherited from Plan.md.
The fourth row is printed as a thermal-mobility modifier; the code's
`s_Q_gamma_value` name expresses its equivalent multiplication of the
heat-of-transport term. The original printed value is retained.

Let $\beta_i^0$ denote Li's unmodified atomic mobility. The main case uses:

$$

\beta_i=9.981\,\beta_i^0,\qquad
\beta_i^0=\frac{1}{RT}\exp\left(\frac{Q_i(c_\gamma,T)}{RT}\right),
\qquad i\in\{U,\mathrm{Zr}\}.

$$

The original composition-dependent $Q_i$ expressions and coefficients remain
those recorded in Step1_2 and implemented in `inputs/kinetics.i`. Their inputs
are the local KKS gamma concentration $c_\gamma$ and temperature in kelvin,
rather than total concentration in a two-phase region.

Before the global chemical-only division by five:

$$

M_c^\beta=\frac{c_{\alpha\beta}V_m}{RT}
\left(2.722\times5.7\times10^{-5}\right)
\exp\left(-\frac{180000}{RT}\right),
\qquad
M_T^\beta=-\frac{0.617\times450000}{V_m}M_c^\beta.

$$

$$

M_c^\gamma=V_m c_\gamma(1-c_\gamma)
\left[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}\right],
\qquad
M_T^\gamma=1.395\,c_\gamma(1-c_\gamma)
\left[15060\,\beta_U-(-105400)\,\beta_{\mathrm{Zr}}\right].

$$

Here $R=8.31446261815324\,\mathrm{J\,mol^{-1}\,K^{-1}}$ and
$V_m=1.249\times10^{-5}\,\mathrm{m^3\,mol^{-1}}$.
The original beta prefactor is 5.7e−5 m²/s, activation energy 180000 J/mol,
and heat of transport 450000 J/mol. The gamma heats are the retained rounded
Mohanty values, 15060 and −105400 J/mol. These values and the subtraction
sign follow the documented Step1_6/Step1_7 interpretation. Alpha kinetics
are unchanged.

With $h=\phi^3(6\phi^2-15\phi+10)$ and
$h_{\alpha\beta}=[1+\tanh((T-935.15)/2)]/2$:

$$

M_c=\frac15\left[(1-h)(1-h_{\alpha\beta})M_c^\alpha+
(1-h)h_{\alpha\beta}M_c^\beta+hM_c^\gamma\right],
\qquad
M_T=(1-h)(1-h_{\alpha\beta})M_T^\alpha+
(1-h)h_{\alpha\beta}M_T^\beta+hM_T^\gamma.

$$

The flux remains $J=-M_c\,\nabla w+M_T\,\nabla T/T$.
The factor 1/5 applies once to chemical mobility after phase interpolation.
Thermal mobility does not receive that factor.

### Separate chemical-only interpretation

The Table 2 labels can also be read as independently scaling $M_c^\gamma$
by 9.981 and $M_T^\gamma$ by 1.395. The diagnostic case sets
`gamma_thermal_multiplier_value = 1`, while retaining the four published
values and every other setup choice. The main case instead uses
`gamma_thermal_multiplier_value = ${s_gamma_value}`.
At an identical state, the diagnostic gamma thermal mobility is the main
expression divided by 9.981.

Both calculations are stored and plotted. Their differences support retaining
shared scaling as the documented working interpretation, but do not uniquely
establish the authors' unpublished implementation.

## 3. Retained setup and effective-property definitions

The complete heat and energy formulas are documented in
[Step1_7's ReadMe](../step1_7_heat/ReadMe.md) and retained in this step's inputs.
Both cases start from fresh uniform $c=0.22$, beginning-of-life heat
equilibrium and its local KKS partition. Neither restarts from an evolved
Step1_7 profile.

| Setting | Value |
| --- | --- |
| Geometry | 1D RZ; radius 2170 µm |
| Boundaries | Natural zero solute/phase flux; heat symmetry at center; surface 900.15 K |
| Heat model | Quasi-steady conduction; Kim mass-fraction conductivity; Galloway composition-dependent source |
| Conductivity correction | 1.0, 0.5, 0.7 at 0, 0.75, 1.5 at.% burnup; linear between knots, then constant |
| Linear power | Adopted 24000 W/m, retaining the Plan's interpretation of the printed 240 W/m unit issue |
| Duration and burnup | Assumed 284 EFPD = 24537600 s; burnup increases linearly to 0.036 |
| Baseline | 1000 linear elements; initial 10 s, maximum 100000 s; adaptive BDF2 |
| Refinement | 2000 elements; initial 5 s, maximum 50000 s |
| Solver | Full Newton coupling; relative `1e-9`, absolute `1e-11`; LU/MUMPS |
| Exact synchronized times | 5112000, 10224000 and 24537600 s |

The duration is not specified in Hirschhorn 2019 and is not adjusted here.
No new physical process, thermal coefficient, phase-transition temperature
or free-energy coefficient is introduced.

For Fig. 7:

$$

\widetilde D_\gamma=\frac{RT}{V_m c_\gamma}M_c^\gamma,
\qquad
\widetilde Q_\gamma^*=-V_m\frac{M_T^\gamma}{M_c^\gamma}.

$$

The first expression follows Eq. 20. Eq. 21 prints a positive ratio; the
negative sign is the explicit conversion used with PALM's thermal-flux
convention. These definitions use the per-phase gamma mobility **before**
the global chemical division by five, as specified in the Plan.
`effective_gamma_profile.csv` also saves the alternative
$\widetilde D_\gamma/5$ and $5\widetilde Q_\gamma^*$ obtained by dividing
that chemical mobility by five.

These are effective-property diagnostics, not the complete mixed PDE mobility
or a thermodynamic-factor-based interdiffusion coefficient. They use the
KKS gamma concentration even where gamma is metastable in the beta-rich region.

The paper says “radial average” without specifying the integration weight.
Both definitions are reported:

$$

\langle A\rangle_r=\frac{1}{r_0}\int_0^{r_0}A(r)\,\mathrm dr,
\qquad
\langle A\rangle_{\mathrm{RZ}}=
\frac{2}{r_0^2}\int_0^{r_0}A(r)\,r\,\mathrm dr.

$$

Neither weighting is silently selected to remove a discrepancy.

## 4. Source extraction and error definitions

Original embedded rasters are retained without rescaling: Fig. 4 is
1033 × 764, Fig. 6 is 1777 × 1475, and Fig. 7 is 1772 × 1458 pixels.
Reference CSVs retain physical and pixel coordinates. Calibration ticks,
source-only guides, masks and exclusions are stored in `reference/`.
Simulation output never enters extraction.

- Fig. 4 retains 479 black prediction coordinates over 9.37–2127.48 µm,
  with maximum gap 68.14 µm, plus phase curves and 435 temperature coordinates.
  Star overlaps and ambiguous curve ink are excluded.
- The 130 PIE points use a template from the isolated star at source pixel
  (293,274), followed by nonmaximum suppression. Its score filters glyph
  detection only. It is not a simulation-agreement criterion.
- Fig. 6 stores all four grey temperature curves and near-center black-curve
  Zr pixels. Center readings are graphical near-axis estimates, not exact
  measurements at $r=0$.
- Fig. 7 preserves the logarithmic vertical axis in panel (a), the linear
  axes elsewhere, and all four curves. Dashed horizontal averages and dotted
  burnup markers are excluded from the curve traces.

Inspect the [Fig. 4](reference/fig4_digitization_overlay.png),
[Fig. 6](reference/fig6_digitization_overlay.png), and
[Fig. 7](reference/fig7_digitization_overlay.png) source overlays.
The Fig. 4/6 reading estimates are about 5 µm, 0.01 atom fraction and 0.5 K.
Fig. 7's vertical estimate is about two pixels, transformed through its axis
calibration. These are tracing estimates, not experimental error bars or
acceptance limits.

For source $c_s(r)$ and calculation $c_m(r)$ over common domain $[a,b]$:

$$

L_2=\left[\int_a^b(c_m-c_s)^2\,\mathrm dr\right]^{1/2},
\qquad
\mathrm{RMS}_r=\frac{L_2}{\sqrt{b-a}},
\qquad
L_{2,\mathrm{relative}}=
\left[\frac{\int_a^b(c_m-c_s)^2\,\mathrm dr}
{\int_a^b c_s^2\,\mathrm dr}\right]^{1/2}.

$$

The integration uses the union of both piecewise-linear curves' knots and
the exact squared-linear-segment integral, with radius in metres. There is
no extrapolation beyond source coverage. PIE uses a separate point RMSE
over the resolved stars, without invented uncertainty or statistical weights.

## 5. Results and source differences

### Final profiles: Fig. 4

| Observable | Source | Main calculation | Calculated − source |
| --- | --- | --- | --- |
| Zr fraction at 500 µm | 0.43827 | 0.44223 | +0.00396 |
| Zr fraction at 1250 µm | 0.01448 | 0.01405 | −0.00043 |
| Zr fraction at 1900 µm | 0.21937 | 0.21124 | −0.00814 |
| Minimum Zr fraction | 0.01448 | 0.01376 | −0.00072 |
| Gamma marker, $\phi=0.75$ (µm) | 923.72 | 836.76 | −86.97 |
| Alpha/beta equal-fraction radius (µm) | 1626.67 | 1631.81 | +5.15 |
| Inner $c=0.02$ crossing (µm) | 1133.73 | 1082.05 | −51.69 |
| Outer $c=0.02$ crossing (µm) | 1344.04 | 1286.81 | −57.23 |

The $c=0.02$ level describes the depleted region; it is not an acceptance
threshold. Source points within about one vertical pixel of its minimum
span 1136.57–1338.16 µm. The calculated minimum is at 1182.65 µm.
A single source argmin (1210.39 µm in the stored trace) is therefore not
a uniquely resolved trough position; it remains in the raw comparison table
with this qualification.

Final center/surface Zr fractions are 0.44719 / 0.02470. The source trace
ends before the surface, so no source value at 2170 µm is invented.
Final temperature RMS difference from the Fig. 4 pixels is 0.540 K.

![Final composition, phases, temperature and flux](results/comparison.png)

The source-curve $L_2$ is $0.00196105\,\mathrm{m^{1/2}}$ over
9.37–2127.48 µm; radial RMS is 0.04261 atom fraction; relative $L_2$ is
0.13330. The separate PIE point RMSE is 0.05446 over 130 stars from
34.92–2113.29 µm, with mean signed difference −0.01695.
These errors include the visible interface and depleted-region displacements.

### Evolution: Fig. 6

| Burnup (at.%) | Calculated center T (°C) | Source center T (°C) | Calculated center Zr | Source center Zr |
| --- | --- | --- | --- | --- |
| 0 | 685.950 | 686.183 | 0.22000 | 0.22089 |
| 0.75 | 738.152 | 737.988 | 0.30165 | 0.30247 |
| 1.50 | 704.935 | 705.094 | 0.37236 | 0.36932 |
| 3.60 | 701.711 | 701.498 | 0.44719 | 0.44297 |

All four comparisons use actual synchronized outputs, without interpolation
across the conductivity kinks. Unlike Step1_7, this step applies the published
optimized values, subject to the interpretation above.

![Four full temperature profiles](results/temperature_profiles.png)

![Thermal and center-composition history](results/thermal_history.png)

![Composition, conductivity and heat-source profiles](results/coupling_profiles.png)

### Effective gamma properties: Fig. 7

At 50 µm, source/calculated diffusivities are
$2.3665\times10^{-14}$ / $2.2549\times10^{-14}\,\mathrm{m^2/s}$,
and heats of transport are −51.848 / −51.706 kJ/mol.
At 950 µm, the values are
$2.9401\times10^{-14}$ / $2.0793\times10^{-14}\,\mathrm{m^2/s}$ and
−55.185 / −51.902 kJ/mol. The larger differences there accompany the
displaced phase transition.

Final ordinary radial averages are
$1.41695\times10^{-14}\,\mathrm{m^2/s}$ and −55.893 kJ/mol.
RZ averages are $9.22528\times10^{-15}\,\mathrm{m^2/s}$ and −59.042 kJ/mol.
Both full histories and their source differences are saved. The source does
not uniquely establish the averaging implementation.

![All four panels of Fig. 7](results/effective_gamma_comparison.png)

### Gamma-modifier interpretation

| Final quantity | Shared gamma scaling: main case | Chemical-only gamma scaling |
| --- | --- | --- |
| Center Zr fraction | 0.44719 | 0.25511 |
| Minimum Zr fraction | 0.01376 | 0.13841 |
| Center temperature (°C) | 701.71 | 706.71 |
| Radial RMS difference from Fig. 4 | 0.04261 | 0.13733 |
| Relative source-curve $L_2$ | 0.13330 | 0.42961 |
| PIE point RMSE | 0.05446 | 0.13561 |
| RZ-average effective gamma heat (kJ/mol) | −59.04 | −6.47 |

The chemical-only case has no $c=0.02$ crossings. Shared scaling gives larger
inward thermal transport and effective heats on the scale of Fig. 7.
It remains the working interpretation; the interface discrepancy remains.

![Comparison of modifier interpretations](results/gamma_interpretation_comparison.png)

## 6. Numerical diagnostics and refinement

Baseline/refinement use 365/634 accepted steps. Their maximum relative mass
changes are $6.66\times10^{-15}$ / $7.99\times10^{-15}$.
Baseline final weak KKS partition, equal-potential and potential-definition
residuals are $4.19\times10^{-12}$, $7.11\times10^{-13}$ and
$1.07\times10^{-13}$, with potential residuals normalized by $RT/V_m$.
Nodal discrepancies are reported separately in `summary.json`.

The heat source retains the printed-fit rounding identity
$1.0000002\,q'(1-B)$. Its maximum relative numerical difference is
$3.44\times10^{-15}$. At nonzero comparison burnups, the maximum free-node
heat residual divided by total source is $2.54\times10^{-12}$.
The sampled initial continuum profile has a separate
$8.33\times10^{-8}$ discretization residual.

The baseline briefly reaches $\phi=1.00274074$ at the center at
1671507.29 s, or 0.24523 at.% burnup. The refined run has no recorded
overshoot outside $[0,1]$. Values are retained without clipping.

| Refined minus baseline | Change |
| --- | --- |
| Center Zr fraction | −0.00001729 |
| Minimum Zr fraction | +0.00000402 |
| Minimum radius | −1.085 µm |
| Gamma marker radius | +0.06234 µm |
| Final center temperature | +0.002267 K |
| Maximum absolute Zr-profile change | 0.007901 at 1299.83 µm |
| Maximum absolute phase-profile change | 0.013550 at 1295.49 µm |
| Maximum absolute temperature-profile change | 0.006133 K at 1076.32 µm |

The largest composition/phase differences occur near the depleted region's
outer edge. Combined mesh/time refinement does not isolate spatial and
temporal errors or establish a convergence order. Baseline/refined relative
source-curve $L_2$ values are 0.13330/0.13366.

![Baseline and refined profiles](results/refinement_comparison.png)

Additional implementation checks:

- 144 material values span six states and three modifier modes. MOOSE/Python
  maximum relative difference is $6.31\times10^{-14}$. The `1e-12` numerical
  guard tests arithmetic equivalence, not publication agreement.
- Unit modifiers recover Step1_7's saved 20-element, 10-second control exactly
  in all six fields.
- The optimized Jacobian check gives relative Frobenius differences
  $8.29\times10^{-8}$ and $7.94\times10^{-8}$ with PETSc `-mat_fd_type ds`.
- Fourteen automated tests cover physical limits, modifier mappings,
  heat-ratio invariance, exact $L_2$ integration, energy branches and
  incomplete/malformed-output guards.

Solver failures remain errors; publication discrepancies do not cause
failure exits. Remaining limitations include the assumed duration, inherited
energy/sign interpretations, modifier ambiguity, graphical source precision,
finite-area PIE sampling and numerical sensitivities above.

## 7. Plan changes

[Plan.md](../../../../doc/Plan.md) now records the implemented step, the exact
Table 2 labels, both modifier interpretations and their consequences.
Approximate targets are supplemented by stored Fig. 4/6/7 coordinates and
actual comparisons. It specifies full Fig. 7 histories, both averaging
definitions, effective-property sign/factor conventions, the resolved PIE
subset, and the $L_2$ domain and normalization.

Shared scaling is retained as an explicit interpretation supported by these
comparisons, rather than an unqualified transcription of Table 2. Earlier
steps and irradiation duration are unchanged; no reproduction-success
criterion is introduced.

## 8. Script reference and usage

Run from this step directory. Use `moose` for solver preparation and execution
with `../../../../palm-opt` and PETSc/MUMPS. Use `analysis` with NumPy, Pillow
and Matplotlib for extraction, analysis, plotting and tests. Extraction also
requires `pdftocairo` and the local PDF. The scripts import the Step 1.1 and
1.2 libraries, and comparisons and the unit control read Step 1.7 data.
The [environment snapshot](results/runtime_environment.json) records package
versions, application hash and the source revision. Original execution logs
retain the temporary staging paths; the commands below resolve the installed
step and application paths automatically.

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --refine
conda run --no-capture-output -n moose python -B scripts/run.py --literal-only
conda run --no-capture-output -n analysis python -B scripts/analyze.py --refine --literal
conda run --no-capture-output -n analysis python -B scripts/plot.py --refine --literal
```

Skip extraction when stored references exist. Omit `--refine` and `--literal`
for the main case alone. Execution prepares/runs only; analysis and plotting
are separate. The runner checks saved final time even when a solver process
returns zero. Paths resolve relative to the owning step; outputs/caches stay
inside it.

| Script/module | Purpose, inputs, outputs and callers | Exact invocation or API |
| --- | --- | --- |
| `scripts/digitize.py` | Reads local PDF, writes original PNG/SVG rasters, calls source modules to write reference CSV/JSON. No solver or plotting. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py`; no flags |
| `scripts/source_curves.py` | Library called by `digitize.py`. Reads RGB arrays; writes Fig. 4 curves/PIE stars, Fig. 6 center Zr pixels, Fig. 7 curves, guides, exclusions and provenance. | With `PYTHONPATH=scripts`: `from source_curves import fig4,fig7,fig6_centers`; `fig4(rgb,reference_path)`, `fig7(rgb,reference_path)`, `fig6_centers(rgb,reference_path)`. Normally use `digitize.py`. |
| `scripts/source_temperature.py` | Library used by `digitize.py` and `source_curves.py`; supplies CSV writing and Fig. 6 temperature extraction. Reads PDF; writes raster, selected/excluded pixels and calibration. | With `PYTHONPATH=scripts`: `from source_temperature import extract_fig6`; `extract_fig6(reference_path)`. Normally use `digitize.py`. |
| `scripts/heat.py` | Inherited conductivity, power and initial heat solution; called by preparation, analysis and tests. CLI prints independent frozen-composition centers; writes nothing. | `conda run --no-capture-output -n analysis python -B scripts/heat.py`. APIs: `conductivity(c,T_K,B)`, `power_density(c,B)`, `homogeneous_profile(r_m,B=0,c=.22)`. |
| `scripts/thermodynamics.py` | Energies, common tangents and KKS partition; Step1_1 checks. Writes initialization/equilibrium CSVs and JSON; called by execution, kinetics, diagnostics, analysis and tests. | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py` prepares baseline only. APIs: `prepare(nx=1000,output='results')`, `energy(phase,c,T_K)`. |
| `scripts/kinetics.py` | Reads Step1_2; evaluates modified mobilities, Gauss-point fluxes and effective properties. Called by analysis/tests; writes nothing. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.3,.6,975))"`. APIs: `evaluate(ca,cg,phi,T_K,thermal_scale=1,**modifiers)`, `flux_table(profile,thermal_scale=1,**modifiers)`, `effective(profile,**modifiers)`. Keywords: `s_D_beta`, `s_gamma`, `s_Q_beta`, `s_Q_gamma`, `gamma_thermal_multiplier`. |
| `scripts/diagnostics.py` | CSV integrity, exact time/profile matching, crossings and weak KKS diagnostics. Called by analysis/tests; reads outputs, writes nothing. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import load_completed; print(load_completed('results')[3])"`. APIs: `read(path)`, `profile_at_time(directory,history,time_s)`, `crossings(x,y,level)`, `kks_checks(profile)`. |
| `scripts/run.py` | Prepares/runs main, refined, diagnostic or control cases. Writes CSV/Exodus, settings, exact command JSON and logs. | `conda run --no-capture-output -n moose python -B scripts/run.py --refine`. Separate modes: `--literal-only`, `--materials-only`, `--unit-control-only`, `--jacobian-only`; use separate commands. |
| `scripts/analyze.py` | Reads completed outputs/references; writes profiles, source/PIE comparisons, heat/burnup tables, effective histories, norms, summaries/hashes and refinement differences. No solver/extraction/plotting. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py --refine --literal`. `--materials-only` or `--unit-control-only` analyze saved controls separately. |
| `scripts/plot.py` | Reads saved analysis/reference data; writes source overlays and comparison, thermal, coupling, Fig. 7, refinement and interpretation PNG/PDF figures. | `conda run --no-capture-output -n analysis python -B scripts/plot.py --refine --literal`. `--reference-only` draws source overlays only. |
| `tests/test_model.py` | Fourteen physical/implementation/integrity tests; temporary files stay in the step's `.cache/` and are removed after testing. | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v` |

Library APIs use `PYTHONPATH=scripts` as above; `reference_path` is a
`pathlib.Path` for this step's `reference/` directory. Controls are independent:

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --materials-only
conda run --no-capture-output -n analysis python -B scripts/analyze.py --materials-only
conda run --no-capture-output -n moose python -B scripts/run.py --unit-control-only
conda run --no-capture-output -n analysis python -B scripts/analyze.py --unit-control-only
conda run --no-capture-output -n moose python -B scripts/run.py --jacobian-only
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v
```

To regenerate figures from existing analyzed data, run **only**:

```bash
conda run --no-capture-output -n analysis python -B scripts/plot.py --refine --literal
```

If only raw MOOSE data exists, analyze first. The main input is `step1_8.i`,
with `inputs/parameters.i` (constants/modifiers), `inputs/kinetics.i`
(shared mobility materials), `inputs/heat_parameters.i` and
`inputs/heat_materials.i`. `inputs/material_check.i` samples the same mobilities.
Main outputs are in `results/`; other cases use its `refinement/`,
`chemical_only/`, `material_checks/`, `unit_control/` and `jacobian/` subdirectories.
