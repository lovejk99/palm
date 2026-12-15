# Step 1.9 — DP-11 and Part 1 comparison

This step applies the Step1_8 optimized material model to DP-11 without fitting
new parameters. It also separates mesh and maximum-time-step changes for the
DP-81 baseline. The DP-11 calculation reaches 7.7 at.% burnup after an **assumed
583.146667 EFPD**. Its final center Zr atom fraction is **0.52934** and center
temperature is **707.47 °C**. The gamma marker is **990.48 µm**, compared with
**1034.60 µm** in the digitized source prediction. These are results and
differences; there is no reproduction-success threshold.

## 1. What changes, and what the data are for

The new physical inputs are DP-11's operating conditions. No new diffusion
dataset, free-energy fit, porosity model, sodium model, or irradiation-enhanced
diffusion term is introduced. All four kinetic modifiers and their interpretations
are retained from [Step1_8](../step1_8_dp81/ReadMe.md).

The source is J. Hirschhorn et al. (2019),
[*A study of constituent redistribution in U–Zr fuels using quantitative
phase-field modeling and sensitivity analysis*](../../../../doc/paper_Hirschhorn_2019),
Journal of Nuclear Materials 523, 143–156. The paper fitted DP-81 and then used
DP-11 as a separate comparison. Here, Fig. 5 supplies the DP-11 prediction
curves and experimental symbols. Neither is used to adjust the inputs.
The resulting two-pin comparison provides the Part 1 reference for subsequent
porosity and sodium calculations.

| Original source information | Location in Hirschhorn (2019) | Use here |
| --- | --- | --- |
| Radius 2170 µm, surface 637 °C, printed linear power 250 W/m, final burnup 7.7 at.% | PDF p. 5 / journal p. 147, paragraph immediately before “3. Methods” | DP-11 geometry and operating inputs; power interpretation explained below |
| 1000-element axisymmetric domain, zero solute flux, specified surface temperature, adaptive stepping | PDF pp. 5–6 / journal pp. 147–148, “3. Methods” | Retained model layout and boundaries |
| Multipliers 2.722, 9.981, 0.617, 1.395 | Table 2, PDF p. 7 / journal p. 149 | Reuse published DP-81 optimization for DP-11 |
| Zr, alpha, beta, gamma and temperature curves; experimental stars | Fig. 5, PDF p. 8 / journal p. 150 | Separate comparisons with source predictions and resolved PIE symbols |
| PIE measurements average approximately 40 × 40 µm regions and were graphically captured from Hofman (1996) | PDF p. 6 / journal p. 148, opening of “4. Model optimization and validation” | Explain graphical precision, sampling area and scatter; do not invent raw measurement data |

The manual transcription and interpretations are stored in
[model_sources.json](reference/model_sources.json). The original embedded
[Fig. 5 raster](reference/hirschhorn_fig5_original.jpg), its lossless
[PNG conversion](reference/hirschhorn_fig5.png), and the extracted page SVG
are retained. No external download is needed.

## 2. Model setup and duration assumption

| Physical quantity / parameter | DP-11 value | Source or reason |
| --- | --- | --- |
| Fuel radius, $r_0$ | 2170 µm; one-dimensional axisymmetric RZ mesh | Hirschhorn (2019) |
| Initial Zr atom fraction, $c_0$ | 0.22, spatially uniform | Hirschhorn (2019); retained Step1_8 initialization |
| Surface temperature, $T_s$ | 910.15 K = 637 °C | Hirschhorn (2019) |
| Linear heat rate, $q'$ | 25000 W/m | Retained Plan interpretation of the printed 250 W/m as 250 W/cm |
| Final burnup, $B_{\mathrm{end}}$ | 0.077 | Hirschhorn (2019) |
| Irradiation duration, $t_{\mathrm{end}}$ | 50383872 s = 583.146667 EFPD | Project scaling assumption below |
| Initial temperature | Uniform-composition heat equilibrium; center 970.937078 K, surface 910.15 K | Project initialization assumption, obtained from the retained heat model |
| Initial phase and KKS partition | Local equilibrium at the initial temperature; gamma at the center | Project initialization assumption; fresh fuel, not an evolved DP-81 restart |
| Solute / phase boundaries | Natural zero total-solute flux and zero normal phase gradient at both ends | Hirschhorn (2019), retained KKS formulation |
| Thermal boundaries | Symmetry at center, fixed surface temperature | Hirschhorn (2019) |
| Mesh / time scheme | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Retained project numerical controls |
| Nonlinear solver controls | Full Newton, relative `1e-9`, absolute `1e-11`, LU/MUMPS | Numerical execution controls, not paper-agreement limits |
| Saved burnup checkpoints | 0, 0.75, 1.50, 3.60 and 7.70 at.% | Conductivity knots plus intermediate/final comparisons |

The power-unit interpretation is inherited from the Plan and Step1_7. The
printed 250 W/m is preserved in the source transcription; 25000 W/m is the
adopted input. It is not a newly fitted power.

Hirschhorn (2019) does not specify the simulation duration. The Plan retains
the DP-81 irradiation time of 284 EFPD quoted from Hofman (1996) in
[*Investigating constituent redistribution in U-Zr metallic fuels: A phase-field
approach incorporating porosity and sodium infiltration*](../../../../doc/paper_Jung_2025)
by Jung et al. (2025). DP-11 time is assumed to scale with burnup divided by
initial linear power:

$$

t_{\mathrm{DP11}}=284\frac{0.077}{0.036}\frac{24}{25}
=583.1466667\,\mathrm{EFPD}=50383872\,\mathrm{s},
\qquad B(t)=0.077\frac{t}{50383872\,\mathrm{s}}.

$$

This is a comparison convention, not a recovered irradiation history or a
time adjusted to match Fig. 5. It does not integrate a separate depletion
model to infer burnup. Source power still decreases with the prescribed
burnup. The nonzero saved times are 4907520, 9815040, 23556096 and 50383872 s.

## 3. Retained parameters, formulas and their origins

| Physical parameter | Value / definition | Source |
| --- | --- | --- |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal molar gas constant |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | Hirschhorn (2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies use local temperature | Hirschhorn (2019), retained simplification |
| Interface width, $l$ | 500 µm | Hirschhorn (2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | Hirschhorn (2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | Derived from the retained interface parameters |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | Derived from the retained interface parameters |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Hirschhorn (2019) |
| Alpha/beta switch temperature, $T_{\alpha\beta}$; scale, $\Delta T$ | 935.15 K; 2 K | Hirschhorn (2019), retained switch orientation |
| Alpha diffusivity prefactor, $D_0^\alpha$; activation energy, $Q_\alpha$ | $2.0\times10^{-7}\,\mathrm{m^2/s}$; 170000 J/mol | Hirschhorn (2019), citing Hofman |
| Beta diffusivity prefactor, $D_0^\beta$; activation energy, $Q_\beta$ | $5.7\times10^{-5}\,\mathrm{m^2/s}$; 180000 J/mol | Hirschhorn (2019) |
| Alpha / beta heats of transport, $Q_\alpha^*$, $Q_\beta^*$ | 200000 / 450000 J/mol | Hirschhorn (2019), citing Kim (2006) and Galloway (2015) |
| Gamma U / Zr heats of transport, $Q_U^*$, $Q_{\mathrm{Zr}}^*$ | +15060 / −105400 J/mol | Mohanty (2011), retained rounded molar values |
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722 | Hirschhorn (2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981, shared chemical/thermal interpretation | Hirschhorn (2019), Table 2; interpretation studied in Step1_8 |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | Hirschhorn (2019), Table 2 |
| Gamma thermal multiplier, $s_{Q,\gamma}$ | 1.395, in addition to shared gamma scaling | Hirschhorn (2019), Table 2 |
| Mixed chemical-mobility reduction, $f_M$ | 5, applied once; no corresponding thermal reduction | Hirschhorn (2019), approximately five; exact 5 is the retained project choice |
| U / Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 / 91.224 g/mol | Retained constants for Kim's atom-to-mass conversion |
| Conductivity multiplier, $k_c(B)$ | 1 at 0; 0.5 at 0.0075; 0.7 at 0.015; linear between knots, then 0.7 | Hirschhorn (2019) |

The free energies originate from Quaini et al. (2018),
[*Contribution to the thermodynamic description of the corium – The U-Zr-O system*](../../../../doc/paper_Quaini_2018),
with the Hirschhorn simplifications and the previously documented combined-phase
correction. The $24T-23500$ J/mol correction follows the expressions documented
in Jung (2025) and Wen et al. (2022),
[*A phase-field model with irradiation-enhanced diffusion for constituent
redistribution in U-10wt%Zr metallic fuels*](../../../../doc/paper_Wen_2022),
as retained in the Plan. Their molar forms are:

$$

G_{\alpha\beta}(c,T)=(1-c)G_U^\beta(T)+c[G_{\mathrm{Zr}}^\alpha(T)+38000]
+RT[(1-c)\ln(1-c)+c\ln c]-7000c(1-c)+24T-23500,
\qquad f_{\alpha\beta}=G_{\alpha\beta}/V_m.

$$

$$

G_\gamma(c,T)=(1-c)G_U^\gamma(T)+cG_{\mathrm{Zr}}^\gamma(T)
+RT_{\mathrm{ref}}[(1-c)\ln(1-c)+c\ln c]
+c(1-c)[28369.0639-14.741714T_{\mathrm{ref}}
+4992.02639(1-2c)+2609.10711(1-2c)^2],
\qquad f_\gamma=G_\gamma/V_m.

$$

Here $c$ means the corresponding KKS phase concentration. Unary SGTE functions,
branches and coefficients are retained in `step1_9.i` and
`scripts/thermodynamics.py`; their source table is in
[Plan.md, Appendix A](../../../../doc/Plan.md#appendix-a-sgte-unary-functions-jmol).
The existing Step1_1 evaluator is read only to check the energy implementation;
none of its files is changed.

Gamma atomic mobilities originate from Li et al. (2010),
[*Computational study of atomic mobility for the bcc phase of the U–Pu–Zr
ternary system*](../../../../doc/paper_Li_2010), Table 2:

$$

\beta_i^0(c_\gamma,T)=\frac{1}{RT}\exp\left(\frac{Q_i(c_\gamma,T)}{RT}\right),
\qquad \beta_i=9.981\,\beta_i^0,
\qquad i\in\{U,\mathrm{Zr}\}.

$$

The original $Q_i$ coefficients and composition polynomials are retained in
`inputs/parameters.i` and `inputs/kinetics.i`, and explained in
[Step1_2](../step1_2_gamma_kinetics/ReadMe.md). The independent analysis evaluator
imports that step read only. These are atomic mobilities; the concentration
and thermodynamic factors remain necessary to construct the coupled flux.

$$

M_c^\gamma=V_m c_\gamma(1-c_\gamma)
[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}],
\qquad
M_T^\gamma=1.395\,c_\gamma(1-c_\gamma)
[15060\beta_U-(-105400)\beta_{\mathrm{Zr}}].

$$

$$

M_c^\beta=\frac{V_m c_{\alpha\beta}}{RT}
(2.722\times5.7\times10^{-5})\exp[-180000/(RT)],
\qquad M_T^\beta=-\frac{0.617\times450000}{V_m}M_c^\beta.

$$

The alpha expressions use its unmodified diffusivity and heat. The phase weights
are $h=\phi^3(6\phi^2-15\phi+10)$ and
$h_{\alpha\beta}=[1+\tanh((T-935.15)/2)]/2$. The weighted chemical mobility is
divided by five; the weighted thermal mobility is not. PALM's flux is
$J=-M_c\,\nabla w+M_T\,\nabla T/T$. The gamma subtraction follows the retained
interpretation of Mohanty et al. (2011),
[*Thermotransport in gamma (bcc) U–Zr alloys: A phase-field model study*](../../../../doc/paper_Mohanty_2011).
Hirschhorn's printed gamma multiplier labels are not silently reinterpreted:
the shared-scaling assumption and its alternative remain documented in Step1_8.

The quasi-steady heat equation and source are:

$$

\frac{1}{r}\frac{\partial}{\partial r}
\left(rk\frac{\partial T}{\partial r}\right)+\dot q=0,
\qquad
\dot q=\frac{q'(1-B)}{\pi r_0^2}(1.248345-1.128840c).

$$

The composition polynomial is from Galloway et al. (2015),
[*Modeling constituent redistribution in U–Pu–Zr metallic fuel using the
advanced fuel performance code BISON*](../../../../doc/paper_Galloway_2015).
Conductivity is $k=k_c(B)k_{\mathrm{U-Zr}}(T,W_{\mathrm{Zr}})$, with
$W_{\mathrm{Zr}}=cM_{\mathrm{Zr}}/[cM_{\mathrm{Zr}}+(1-c)M_U]$, from Kim et al.
(2014), [*Thermal conductivities of actinides (U, Pu, Np, Cm, Am) and uranium-alloys
(U–Zr, U–Pu–Zr and U–Pu–TRU–Zr)*](../../../../doc/paper_Kim_2014).
All conductivity coefficients are retained in `inputs/heat_materials.i` and
`scripts/heat.py`, with the full formula and source table in
[Step1_7's ReadMe](../step1_7_heat/ReadMe.md). No density or heat capacity is
introduced for this quasi-steady solve.

## 4. Source extraction and comparison definitions

`reference/fig5_*.csv` stores the measured physical coordinates and their original
pixel coordinates. There are 603 Zr-curve points, 416 alpha points, 758 beta
points, 723 gamma points, 466 temperature points and 118 resolved PIE stars.
The alpha zero line is overprinted by other curves over part of the radius;
its retained coordinates start at 980.41 µm. Missing color pixels are not
replaced by invented measurements.

| Axis | Source tick pixels | Physical tick values |
| --- | --- | --- |
| Radius | 140.5, 317, 493, 669, 845 | 0, 500, 1000, 1500, 2000 µm |
| Atom / phase fraction | 15.5, 123.5, 232, 340.5, 449.5, 558 | 1, 0.8, 0.6, 0.4, 0.2, 0 |
| Temperature | 82, 154, 227, 299, 372, 444, 516 | 700, 690, 680, 670, 660, 650, 640 °C |

The fitted conversions, original raster hash, extraction rules and reading
estimates are in [fig5_digitization.json](reference/fig5_digitization.json).
Manual source-image guides locate the black prediction line; retained ink
pixels determine its coordinates. Wider corridors handle steep segments.
PIE stars use an isolated source star as a template and are stored separately.
Colored lines and the grey dashed temperature line use separate pixel masks.

![Original Fig. 5 with measured coordinates](reference/fig5_digitization_overlay.png)

The source Zr trace spans 9.37–2161.56 µm; its largest missing interval is
62.46 µm. Curves are joined linearly only between saved coordinates, without
extrapolating to the center or surface. The nominal graphical reading estimates
are about 5 µm, 0.01 atom fraction and 0.5 K. They are neither experimental error
bars nor agreement thresholds. One source pixel corresponds to 2.839 µm,
0.001843 atom fraction or 0.1381 K; the rounded estimates allow roughly two
horizontal pixels and several vertical pixels for line thickness and selection.
They are descriptive tracing allowances, not statistically estimated errors.
Obscured steep sections have additional ambiguity.
[Source marker brackets](results/source_marker_brackets.csv) retain both points
used for each interpolated crossing. Their spacing is not a statistical
uncertainty estimate.

For prediction-curve comparisons, the exact squared difference between two
piecewise-linear curves is integrated over their common radius interval
$[a,b]$, using metres:

$$

L_2=\left[\int_a^b(c_m-c_s)^2\,\mathrm{d}r\right]^{1/2},
\qquad \mathrm{RMS}_r=\frac{L_2}{\sqrt{b-a}},
\qquad L_{2,\mathrm{relative}}=
\left[\frac{\int_a^b(c_m-c_s)^2\,\mathrm{d}r}
{\int_a^b c_s^2\,\mathrm{d}r}\right]^{1/2}.

$$

The calculation uses the union of both curves' knots. PIE comparison instead
uses point RMSE at the 118 resolved stars, without statistical weighting or an
assumed measurement uncertainty. These are separate questions: reproduction of
the paper's prediction and comparison with its graphical experimental data.

## 5. DP-11 results and numerical diagnostics

| Observable | Source prediction | Calculation | Calculated − source |
| --- | --- | --- | --- |
| Gamma marker, $φ=0.75$ (µm) | 1034.60 | 990.48 | -44.12 |
| Alpha/beta equal-fraction radius (µm) | 1769.37 | 1780.58 | +11.21 |
| Zr fraction at 500 µm | 0.52027 | 0.52104 | +0.00077 |
| Zr fraction at 1250 µm | 0.01351 | 0.01252 | -0.00099 |
| Zr fraction at 1900 µm | 0.19505 | 0.19724 | +0.00219 |
| Minimum Zr fraction | 0.01264 | 0.01224 | -0.00039 |
| Inner depleted-region $c=0.02$ crossing (µm) | 1056.85 | 1011.64 | -45.21 |
| Outer depleted-region $c=0.02$ crossing (µm) | 1378.85 | 1346.04 | -32.82 |
| Near-surface $c=0.02$ crossing (µm) | 2143.58 | 2146.15 | +2.57 |

Final center/surface Zr fractions are 0.52934 / 0.01704.
The source curve does not reach either endpoint, so source endpoint values
are not extrapolated. Zr radial RMS difference is **0.04924**,
relative $L_2$ is **0.13447**, and $L_2$ is
0.00228442 $\mathrm{m^{1/2}}$ over 9.37–2161.56 µm.
The temperature radial RMS difference is **0.868 K** over
12.21–2155.88 µm; its largest absolute difference is
1.370 K.

PIE point RMSE is **0.07981 atom fraction** over 118 resolved
stars from 40.60–2130.32 µm. The mean signed difference
is +0.02469. This retains the higher predicted center
composition and the visible discrepancies in the depleted region, without
using the prediction curve as a substitute for experimental data.

![DP-11 composition, phase, temperature and flux comparison](results/comparison.png)

The source minimum is nearly flat: retained points within one vertical pixel
of the minimum extend from 1065.59 to 1369.39 µm. The calculated minimum is
at 1182.65 µm. A single minimum-position difference would overstate the
resolution of the source. The first two $c=0.02$ crossings bound the central
depleted region; the third is the separate near-surface depletion. The chosen
level describes profile shape and is not an acceptance criterion.

![DP-11 profiles at saved burnups](results/evolution_profiles.png)

![DP-11 thermal history](results/thermal_history.png)

Fig. 5 supplies final profiles, not a DP-11 thermal-history dataset. The history
plots above show calculated evolution and a separate frozen-composition heat
solution. Final fluxes remain nonzero; reaching the irradiation end time does
not imply steady redistribution.

The DP-11 run used **636 accepted steps** and reached exactly
50383872 s. Maximum relative solute-mass change was
7.105e-15. The recorded phase-field range was
0.00033668–1.00000000; no recorded value was clipped.
The maximum center temperature was 749.800 °C at
0.750 at.% burnup.

| Numerical diagnostic | Value |
| --- | --- |
| Final weak KKS partition residual | 1.124e-15 |
| Final weak equal-potential residual, normalized by $RT/V_m$ | 1.196e-14 |
| Final weak potential-definition residual, normalized by $RT/V_m$ | 9.889e-15 |
| Maximum final nodal partition discrepancy | 0.000684859 |
| Maximum final nodal potential discrepancy | 3.09273 J/mol |
| Maximum integrated-power relative error including printed-fit rounding | 3.664e-15 |
| Maximum free-node heat residual / total source at nonzero checkpoints | 2.903e-12 |
| Initial sampled-continuum heat residual / total source | 8.333e-08 |

The source polynomial retains its printed rounding:
$1.248345-1.128840\times0.22=1.0000002$. Integrated-power diagnostics therefore
use $1.0000002q'(1-B)$. The finite-element boundary reaction is the weak-form
heat balance; the last-element gradient flux is a separate diagnostic and need
not equal that reaction exactly on a finite mesh. Likewise, weak KKS residuals
and nodal discrepancies measure different quantities and are reported separately.

Eight tests cover pin-dependent initialization, radial heat balance, burnup
synchronization, exact curve integration, absent/multiple crossings, malformed
data and incomplete output. The DP-11 Jacobian check reports relative Frobenius
differences 8.08e−8, 8.23e−8 and 8.98e−8 using PETSc `-mat_fd_type ds`.
These checks concern implementation and data integrity. Publication differences
do not cause failure exits; actual execution failures and incomplete runs do.

## 6. DP-81 mesh/time studies and Part 1 comparison

The mesh series uses 500, 1000 and 2000 elements at a 100000 s maximum time
step. The time-cap series uses 100000, 50000 and 25000 s with 1000 elements.
Both hold the initial time step at 10 s and retain the same adaptive controls,
initialization and burnup synchronization. These vary numerical controls
separately; adaptive accepted time sequences may still differ between meshes.
They do not establish a formal spatial or temporal convergence order.

The existing Step1_8 1000-element baseline is read without rewriting it.
Step1_8's paired refinement (2000 elements, 50000 s cap, 5 s start) is also
reported separately. All new study outputs and analyses are in this step's
`results/dp81_studies/` directory.

| Case | Elements | Maximum step (s) | Initial step (s) | Accepted steps | Center Zr | Gamma marker (µm) | Maximum phase field |
| --- | --- | --- | --- | --- | --- | --- | --- |
| mesh_500 | 500 | 100000 | 10 | 338 | 0.44718940 | 836.71786 | 1.00274699 |
| baseline | 1000 | 100000 | 10 | 365 | 0.44718850 | 836.75619 | 1.00274074 |
| mesh_2000 | 2000 | 100000 | 10 | 436 | 0.44718879 | 836.81861 | 1.00273911 |
| time_half | 1000 | 50000 | 10 | 566 | 0.44717043 | 836.79647 | 1.00339168 |
| time_quarter | 1000 | 25000 | 10 | 1009 | 0.44716607 | 836.87132 | 0.99999884 |
| paired_refinement | 2000 | 50000 | 5 | 634 | 0.44717121 | 836.81852 | 0.99999884 |

| Case vs 1000-element baseline | Maximum absolute Zr difference | Maximum absolute phase-field difference | Maximum absolute T difference (K) |
| --- | --- | --- | --- |
| mesh_500 | 0.009554 | 0.015712 | 0.006709 |
| mesh_2000 | 0.006732 | 0.011482 | 0.005083 |
| time_half | 0.005358 | 0.009344 | 0.004593 |
| time_quarter | 0.015557 | 0.026828 | 0.012278 |
| paired_refinement | 0.007901 | 0.013550 | 0.006133 |

Differences use the union of radial knots, so maxima are not limited to coarse
nodes. [comparison.csv](results/dp81_studies/comparison.csv) also contains
radial RMS differences and source-curve differences;
[pairwise_differences.csv](results/dp81_studies/pairwise_differences.csv) gives
adjacent mesh/time changes with their radius of maximum difference.

![Independent DP-81 studies](results/dp81_studies/independent_studies.png)

![Phase and temperature differences](results/dp81_studies/phase_temperature_differences.png)

Mesh-series maximum Zr differences decrease from 0.009554 (500 to 1000 elements)
to 0.006732 (1000 to 2000). The time-cap sequence is not monotonic: the adjacent
maximum Zr difference is 0.005358 for 100000 to 50000 s, then 0.010200 for
50000 to 25000 s. The largest Zr/phase differences occur near the depleted
region's outer edge, around 1295–1302 µm.

The small transient phase overshoot persists in the mesh series and is larger
at the 50000 s cap. No overshoot is recorded at the 25000 s cap or in the earlier
paired refinement. This is observed numerical sensitivity, not a demonstrated
convergence order or evidence that mesh refinement alone removes the overshoot.
The separate gamma-marker positions span 836.72–836.87 µm; the source marker
is 923.72 µm. The source-position difference remains much larger than the marker
changes in these studies. That observation does not eliminate sensitivity in
other parts of the profile. Maximum relative mass changes for these cases
remain below 8.0e−15.

| Pin | Final burnup (at.%) | Assumed duration (EFPD) | Center Zr | Minimum Zr | Center T (°C) | Gamma marker (µm) | Alpha/beta marker (µm) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DP-81 | 3.6 | 284.000000 | 0.44719 | 0.01376 | 701.711 | 836.76 | 1631.81 |
| DP-11 | 7.7 | 583.146667 | 0.52934 | 0.01224 | 707.473 | 990.48 | 1780.58 |

![DP-81 and DP-11 final profiles](results/two_pin_comparison.png)

The two pins differ in temperature, power, final burnup and assumed duration.
Their difference cannot be attributed to any one of those factors alone.
The [Part 1 ReadMe](../ReadMe.md) collects this comparison and the independent
numerical studies. Remaining limitations include the duration assumption,
inherited free-energy and thermal-sign interpretations, shared gamma scaling,
graphical extraction, finite-area PIE sampling, and the absence of an independent
DP-11 refinement study in this step. DP-81 sensitivity does not establish
DP-11 discretization error.

## 7. Clarifications made to the Plan

[Plan.md](../../../../doc/Plan.md) now gives the exact duration implied by its
existing scaling formula and the saved DP-11 burnup checkpoints. Its numerical
study instructions specify which control is held fixed and retain the initial
10 s step for the independent series. They distinguish these studies from the
previous paired refinement and acknowledge adaptive time-sequence differences.
It also links the Part 1 report and requires source gaps and marker brackets
to remain visible. No material parameter, physical mechanism or fitting target
was changed. Calculated outcomes remain in the ReadMes rather than the Plan.

## 8. Script reference and usage

Run from `step1_9_dp11`. Use `moose` for solver preparation and execution
with `palm-opt` and PETSc/MUMPS. Use `analysis` with NumPy, Pillow and
Matplotlib for extraction, analysis, plotting and tests. Extraction also
needs `pdftocairo` and the local PDF.
The [environment snapshot](results/runtime_environment.json) records versions,
application hash and repository revision. No package installation or application
change was needed. Execution logs retain temporary staging paths; scripts resolve
the installed step and application paths from their own location.

The complete workflow is:

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py
conda run --no-capture-output -n moose python -B scripts/run.py --studies
conda run --no-capture-output -n analysis python -B scripts/analyze.py --studies
conda run --no-capture-output -n analysis python -B scripts/plot.py --studies
```

Skip extraction if the stored references exist. The manually transcribed
`reference/model_sources.json` is maintained separately; `digitize.py` does
not generate it. Execution prepares inputs and runs the solver only. Analysis
and plotting are separate operations. New runs replace the selected case's
raw outputs; other cases and earlier steps are not rewritten.

| Script / module | Function, inputs, outputs or side effects | Invocation / API from the step directory |
| --- | --- | --- |
| `scripts/config.py` | Pin conditions, case controls, output paths and synchronization times; imported by extraction, preparation, execution, analysis, plotting and tests; writes nothing | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from config import PINS, sync_times; print(PINS['dp11'], sync_times('dp11'))"` |
| `scripts/digitize.py` | Reads Hirschhorn PDF page 8; writes original embedded JPG, converted PNG, page SVG, source CSVs and provenance JSON under `reference/`; calls `source_curves.py` | `conda run --no-capture-output -n analysis python -B scripts/digitize.py`; no flags |
| `scripts/source_curves.py` | Source-only curve tracing and resolved-star extraction; library used by `digitize.py`; writes coordinate, guide and exclusion CSVs plus extraction metadata | With `PYTHONPATH=scripts`: `from source_curves import extract`; `extract(rgb_array, reference_path)`, where the array is RGB and the path is a `pathlib.Path`; normally call `digitize.py` |
| `scripts/heat.py` | Retained conductivity/source correlations and independent Kirchhoff initialization; used by preparation, analysis and tests; CLI prints frozen-composition centers without writing data | `conda run --no-capture-output -n analysis python -B scripts/heat.py`; APIs `conductivity(c,T_K,B)`, `power_density(c,B,pin='dp11')`, `homogeneous_profile(r_m,b=0,c=.22,pin='dp11')` |
| `scripts/thermodynamics.py` | Simplified energies, equilibrium and KKS preparation; reads Step1_1 evaluator; writes initialization/equilibrium CSVs and JSON; used by execution, kinetics, diagnostics, analysis and tests | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py` prepares the DP-11 baseline; API `prepare(nx=1000,output='results',pin='dp11')`; `energy(phase,c,T_K)` writes nothing |
| `scripts/kinetics.py` | Independent modified mobilities, FE Gauss-point fluxes and effective gamma diagnostics; imports Step1_2 read only; called by analysis; writes nothing | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.3,.6,975))"`; APIs `evaluate(ca,cg,phi,T_K,**modifiers)`, `flux_table(profile)`, `effective(profile)`; modifier keywords match Step1_8 |
| `scripts/diagnostics.py` | Strict numeric table loading, completed-time/profile matching, phase crossings and weak KKS checks; used by analysis and tests; writes nothing | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import load_completed; print(load_completed('results')[3])"`; use `expected_end=24537600` for DP-81; also `read(path)`, `crossings(x,y,level)`, `kks_checks(profile)` |
| `scripts/comparison.py` | Exact piecewise-linear curve norms on the common domain; called by analysis and tests; writes nothing | With `PYTHONPATH=scripts`: `from comparison import curve_l2`; `curve_l2(r_um,calculated,source_r_um,source_values)` returns domain, norms and maximum difference |
| `scripts/run.py` | Prepares and runs a selected case, sequential independent studies, or Jacobian check; writes raw CSV/Exodus data, case/command/hash JSON and logs; no extraction, analysis or plotting | `conda run --no-capture-output -n moose python -B scripts/run.py`; alternatives `--studies`, `--case mesh_500`, `--case mesh_2000`, `--case time_half`, `--case time_quarter`, `--case dp11`, or `--jacobian-only`; modes are mutually exclusive |
| `scripts/analyze.py` | Reads completed raw output and stored source coordinates; writes profiles, fluxes, comparison tables, heat diagnostics, source marker brackets and summaries; `--studies` also reads existing Step1_8 baseline and paired refinement | `conda run --no-capture-output -n analysis python -B scripts/analyze.py --studies`; omit the flag for DP-11 and two-pin analysis, or use `--case NAME` to analyze one new case |
| `scripts/plot.py` | Reads saved reference/analysis tables only; writes source overlay and DP-11, two-pin and study figures as PNG/PDF; cache stays in this step | `conda run --no-capture-output -n analysis python -B scripts/plot.py --studies`; omit the flag for DP-11/two-pin figures; `--reference-only` draws only the source overlay |
| `tests/test_model.py` | Eight physical and data-integrity tests; temporary preparation/data files are created inside `.cache/` and removed after testing | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v` |

Library-only APIs use `PYTHONPATH=scripts` as shown above. The material input
files are `inputs/parameters.i`, `inputs/kinetics.i`, `inputs/heat_parameters.i`
and `inputs/heat_materials.i`; the main input is `step1_9.i`.
`inputs/material_check.i` is retained from Step1_8 for optional direct mobility
probes; those material formulas are unchanged, and its use is documented there.

To regenerate every figure from existing analyzed data, run **only**:

```bash
conda run --no-capture-output -n analysis python -B scripts/plot.py --studies
```

If only raw data exist, run analysis first. Full study analysis requires saved
Step1_8 baseline and paired-refinement outputs. The DP-11 case writes to
`results/`; new DP-81 cases write to `results/dp81_studies/NAME/`; the Jacobian
check writes to `results/jacobian/`. Analysis of old Step1_8 outputs writes only
to this step's `baseline/` and `paired_refinement/` study directories. Step1_1
and Step1_2 modules are read-only dependencies; Step1_3 is not used.
