# Part 1 — Hirschhorn U–Zr models, sources and reproduction results

This is the overview of **all nine active steps in `p1_hirschhorn`**: material
data, diffusion couples, radial fuel calculations, and the final DP-81/DP-11
comparison. Each step's own `ReadMe.md` contains its detailed equations,
original source data, numerical diagnostics and commands. The
[project Plan](../../../doc/Plan.md) describes the proposed methods; this report
describes the work and artifacts currently available.

**Scope and completion are different.** Calculations and reports exist for
Steps1_1–1_9. The expanded, three-panel Li Fig. 2 comparison requested in the
Plan is still outstanding in Step1_2: its stored source check contains only
two readings at 1100 K. Step1_9 completed the DP-11 run and the planned DP-81
numerical studies; that does not complete the outstanding Step1_2 source check
or establish agreement with every published result.

Read this document in the following order:

1. [Step sequence and model setup](#1-step-sequence-and-model-setup).
2. [Sources and the role of their data](#2-sources-and-the-role-of-their-data).
3. [Results from the material and diffusion-couple steps](#3-material-and-diffusion-couple-results).
4. [Results from the radial fuel steps](#4-radial-fuel-results).
5. [Numerical sensitivity](#5-dp-81-mesh-and-time-step-studies).
6. [Assumptions and unfinished work](#6-assumptions-limitations-and-unfinished-work).
7. [Files and archives](#7-directory-and-data-guide).
8. [Script references and regeneration](#8-script-reference-and-usage).

## 1. Step sequence and model setup

The main fuel-model source is Hirschhorn et al. (2019), *A study of constituent
redistribution in U–Zr fuels using quantitative phase-field modeling and
sensitivity analysis*. The preparatory diffusion couples use Li et al. (2010)
and Hirschhorn et al. (2020). Consequently, Part 1 is a connected collection of
material preparation and selected reproduction cases, not a reproduction of
every figure in the 2019 paper.

Composition $c$ means **Zr atom fraction** throughout. Step1_3 also reports
crossings in U atom fraction, $x_U=1-c$. A phase field is distinct from a species
fraction. Temperatures in the inputs are in kelvin; plotted temperatures may
be in degrees Celsius. EFPD means effective full-power days.

| Step and detailed report | New mechanism or factor; purpose | Model setup | Published comparison / current deliverable |
| --- | --- | --- | --- |
| [1.1 — Thermodynamics](step1_1_thermo/ReadMe.md) | Prepare original Quaini and simplified Hirschhorn free energies and composition derivatives | One-element material evaluation; no diffusion PDE | Five energy functions; unary-source and temperature-branch checks; supplies later inputs |
| [1.2 — Gamma kinetics](step1_2_gamma_kinetics/ReadMe.md) | Prepare U and Zr tracer diffusivities and convert them to chemical mobility | Material evaluations at five composition/temperature states; no diffusion PDE or refitting | Li Table 2 transcription, diffusion-coefficient CSV, two Li Fig. 2 readings at 1100 K; full three-panel source comparison remains pending |
| [1.3 — Gamma diffusion couple](step1_3_gamma_couple/ReadMe.md) | First spatial diffusion calculation using original gamma energy and Li mobility | 1D Cartesian, −1000 to +1000 µm; 1000 elements; 1223 K; 120 h; initial Zr fractions 0.999 and 0.13 | Li Fig. 5b and its Muller experimental symbols; profile positions and Boltzmann–Matano analysis |
| [1.4 — Beta/gamma couple](step1_4_beta_gamma_couple/ReadMe.md) | Add a moving two-phase interface and Kim–Kim–Suzuki (KKS) phase partition; compare two published mobility choices | 1D Cartesian, −161 to 839 µm; initial interface 339 µm; 1000 elements; 1023.15 K; 16.5 h | Hirschhorn (2020), Table 1 and both Fig. 7 curves; equilibrium interpretation from Fig. 2 |
| [1.5 — Prescribed-temperature fuel](step1_5_kks_prescribed_T/ReadMe.md) | Introduce simplified radial KKS fuel model and a fixed nonuniform temperature; chemical diffusion only | DP-81 radius 2170 µm; 1000 elements; initially uniform $c=0.22$; assumed 284 EFPD | Temperature extracted from Hirschhorn (2019) Fig. 3 is imposed; phase curves provide full-model context |
| [1.6 — Thermal migration](step1_6_thermotransport/ReadMe.md) | Add the explicit temperature-gradient flux while retaining Step1_5 temperature, energies and initial fields | Same DP-81 geometry, prescribed temperature and 284 EFPD | Full Fig. 3 prediction-curve comparison; zero-thermal control and paired refinement |
| [1.7 — Coupled heat conduction](step1_7_heat/ReadMe.md) | Solve temperature using composition-dependent conductivity and heating, with a burnup correction | DP-81; fixed surface 900.15 K; adopted 24000 W/m; final burnup 0.036; assumed 284 EFPD | Fig. 3 unoptimized profiles; four Fig. 6 temperature curves are contextual because Fig. 6 uses optimized modifiers |
| [1.8 — Optimized DP-81](step1_8_dp81/ReadMe.md) | Apply four published kinetic modifiers; examine the gamma-modifier interpretation separately | Retain Step1_7 operating conditions and duration; start from fresh fuel | Fig. 4 profiles and resolved PIE stars, Fig. 6 temperature/composition evolution, all four Fig. 7 effective-property panels |
| [1.9 — DP-11 and numerical studies](step1_9_dp11/ReadMe.md) | Retain the optimized material model; change pin conditions; separately vary DP-81 mesh and time cap | DP-11 surface 910.15 K; adopted 25000 W/m; final burnup 0.077; assumed 583.146667 EFPD | Fig. 5 profiles and resolved PIE stars; two-pin comparison; independent DP-81 studies |

Steps1_1 and 1_2 supply reusable material functions. Step1_3 uses them in a
single-phase couple; Step1_4 tests the moving-interface formulation. Step1_5
starts the radial fuel sequence, and Steps1_6–1_8 add thermal migration, heat
feedback and the published modifiers in turn. Step1_9 changes pin conditions.
**Each fuel case starts from its own fresh-fuel initialization**; the sequence
reuses model ingredients rather than restarting from the preceding irradiated
profile. Later analysis scripts also read earlier outputs for comparisons.

The couple and fuel models have different interface parameters. Step1_4 uses
interface width $l=10\,\mathrm{\mu m}$, interface energy
$\sigma=1\,\mathrm{J/m^2}$, molar volume
$V_m=1.309\times10^{-5}\,\mathrm{m^3/mol}$ and beta interaction energy
$L_\beta^{(0)}=21500\,\mathrm{J/mol}$, following Hirschhorn (2020).
Steps1_5–1_9 instead use the following retained fuel-model values:

| Physical parameter | Value | Source |
| --- | --- | --- |
| Initial Zr atom fraction, $c_0$ | 0.22 | Hirschhorn (2019) |
| Fuel radius, $r_0$ | 2170 µm | Hirschhorn (2019) |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | Hirschhorn (2019) |
| Interface width, $l$ | 500 µm | Hirschhorn (2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | Hirschhorn (2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | Derived from the retained interface parameters |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | Derived from the retained interface parameters |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Hirschhorn (2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies still use local temperature | Hirschhorn (2019), retained simplified energy |
| Alpha/beta switching temperature, $T_{\alpha\beta}$; switching scale, $\Delta T$ | 935.15 K; 2 K | Hirschhorn (2019), with the documented switch interpretation |
| Mixed chemical-mobility divisor, $f_M$ | 5; applied once from Step1_5 onward | Hirschhorn (2019) states approximately five; exact 5 is the project choice |

The radial model evolves one gamma phase field, $\phi$, and uses two KKS
concentrations: combined alpha/beta and gamma. A temperature switch separates
alpha and beta kinetic contributions. It does not evolve three independent
phase fields. All solute boundaries are natural zero-total-flux boundaries;
the heat solve uses center symmetry and a prescribed surface temperature.

## 2. Sources and the role of their data

### Source map

| Paper or primary source | Data obtained and why needed | Where the original coefficients or coordinates are documented |
| --- | --- | --- |
| [Hirschhorn et al. (2019), *A study of constituent redistribution in U–Zr fuels using quantitative phase-field modeling and sensitivity analysis*](../../../doc/paper_Hirschhorn_2019) | Fuel-model equations, interface parameters, operating conditions, conductivity correction and Table 2 modifiers; Figs. 3–7 supply the selected comparisons | Steps1_5–1_9 ReadMes, input files and `reference/` directories |
| [Hirschhorn et al. (2020), *Reexamination of a U-Zr diffusion couple experiment using quantitative phase-field modeling and sensitivity analysis*](../../../doc/paper_Hirschhorn_2020) | Beta/gamma couple conditions, modified beta interaction, fitted mobilities, Table 1 and Fig. 7 | [Step1_4 model and source data](step1_4_beta_gamma_couple/ReadMe.md#model-and-source-data), `reference/table1.csv` and curve coordinates |
| [Quaini et al. (2018), *Contribution to the thermodynamic description of the corium – The U-Zr-O system*](../../../doc/paper_Quaini_2018) | Phase free energies and thermodynamic driving forces | [Step1_1](step1_1_thermo/ReadMe.md), the Plan's Appendix A, and each step's selected energy expressions |
| [Archived SGTE / PURE5.1 unary functions](../../../doc/unary_audit/PURE5funct_SEQ.TDB) and [phase parameters](../../../doc/unary_audit/PURE5param.TDB) | Original temperature-dependent pure-element Gibbs-energy coefficients and branches | [Unary audit](../../../doc/unary_audit/), Step1_1 source comparisons and the Plan's Appendix A |
| [Li et al. (2010), *Computational study of atomic mobility for the bcc phase of the U–Pu–Zr ternary system*](../../../doc/paper_Li_2010) | Table 2 gamma kinetic coefficients, explicitly cited by Hirschhorn (2019); Fig. 2 source curves and Fig. 5b couple comparison | [Step1_2 coefficient table](step1_2_gamma_kinetics/ReadMe.md#3-original-diffusion-formulas-and-coefficients) and Step1_3 `reference/` |
| [Mohanty et al. (2011), *Thermotransport in gamma (bcc) U–Zr alloys: A phase-field model study*](../../../doc/paper_Mohanty_2011) | Species heats of transport and the adopted gamma subtraction convention; needed for thermal migration | [Step1_6 original thermal data and sign choices](step1_6_thermotransport/ReadMe.md#2-sources-original-data-and-their-use) |
| [Kim et al. (2014), *Thermal conductivities of actinides (U, Pu, Np, Cm, Am) and uranium-alloys (U–Zr, U–Pu–Zr and U–Pu–TRU–Zr)*](../../../doc/paper_Kim_2014) | Temperature- and Zr-mass-fraction-dependent conductivity; Hirschhorn's source for fresh-fuel heat conduction | [Step1_7 original heat coefficients](step1_7_heat/ReadMe.md#2-equations-original-coefficients-and-units) and `reference/heat_sources.json` |
| [Galloway et al. (2015), *Modeling constituent redistribution in U–Pu–Zr metallic fuel using the advanced fuel performance code BISON*](../../../doc/paper_Galloway_2015) | Published composition-dependent power fit, used to redistribute volumetric heating | Step1_7 heat-source formulas and provenance |
| [Jung et al. (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*](../../../doc/paper_Jung_2025) | Quoted DP-81 irradiation duration from Hofman (1996), power-unit context, and a cross-check on simplified-energy notation | Explicit assumptions in Steps1_5–1_9; its porosity/sodium model is deferred to Part 2 |
| [Wen et al. (2022), *A phase-field model with irradiation-enhanced diffusion for constituent redistribution in U-10wt%Zr metallic fuels*](../../../doc/paper_Wen_2022) | Cross-check on the combined alpha/beta energy correction, also printed by Jung | [Plan source interpretations](../../../doc/Plan.md#33-part-1-source-interpretations); its explicit irradiation-enhancement model is deferred to Part 3 |

### Why gamma diffusivities alone do not supply the complete fuel model

Step1_2 supplies two gamma tracer-diffusivity functions, $D_U^*(c,T)$ and
$D_{\mathrm{Zr}}^*(c,T)$. These are the diffusion data required by Hirschhorn's
cited Li assessment. The additional inputs in later steps describe phase
equilibrium, interfaces, thermal migration and temperature evolution; they
are not additional gamma diffusion datasets or a repeat of Li's fitting.

With atomic mobility $\beta_i$, gas constant $R$, molar volume $V_m$, and
gamma free-energy density $f_\gamma$, the isothermal connection is:

$$

D_i^*=RT\beta_i,\qquad
M_c^\gamma=V_m c_\gamma(1-c_\gamma)
[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}],\qquad
\widetilde D_\gamma=M_c^\gamma\frac{\partial^2 f_\gamma}{\partial c_\gamma^2}.

$$

Thus tracer diffusion, chemical mobility and interdiffusion are distinct
quantities. The last expression includes the thermodynamic curvature.
The effective gamma diffusivity plotted for Hirschhorn Fig. 7 in Step1_8 uses
the paper-specific convention described there and should not be substituted
for this curvature-based interdiffusion coefficient without that distinction.

From Step1_6, chemical-potential diffusion and thermal migration contribute
to the flux, with outward radius taken as positive:

$$

\mathbf J=-M_c\,\nabla w+\frac{M_T}{T}\,\nabla T.

$$

Here $w$ is the chemical potential associated with energy density, $M_c$ is
chemical mobility and $M_T$ is thermal mobility. From Step1_7, temperature
is calculated from the retained quasi-steady heat balance. The key additional
inputs are conductivity $k$ and volumetric heat source $\dot q$:

$$

0=\frac{1}{r}\frac{\partial}{\partial r}
\left(rk\frac{\partial T}{\partial r}\right)+\dot q,
\qquad k=k_c(B)k_{\mathrm{U-Zr}}(T,W_{\mathrm{Zr}}),
\qquad \dot q=\frac{q'(1-B)}{\pi r_0^2}(1.248345-1.128840c).

$$

The linear heat rate is $q'$, burnup as an atom fraction is $B$, and Zr mass
fraction is $W_{\mathrm{Zr}}$. The conductivity multiplier $k_c(B)$ is 1, 0.5
and 0.7 at burnups 0, 0.0075 and 0.015, linear between knots and constant
thereafter. Kim's mass fraction is computed from atom fraction using U and Zr
molar masses; it is not replaced by $c$. Full coefficients, formulas and units
remain in the linked step reports.

### Distinguishing the source data

| Data type | What it represents | Use in Part 1 |
| --- | --- | --- |
| Published coefficient tables | Assessed or fitted physical-model parameters, rather than raw experiments | Build energies, mobilities, conductivity and heat generation |
| Published prediction curves | Results from the source authors' model | Compare calculated profiles; they are not experimental measurements |
| Resolved experimental symbols | Graphically extracted subsets of experimental data reproduced in the papers | Compare separately from prediction curves; retain sampling and digitization limitations |
| Fig. 3 temperature pixels | A published full-model temperature curve | Prescribe the smooth temperature in Steps1_5–1_6; use only as comparison data once heat is solved |
| Numerical controls and refinements | Calculations that test implementation or discretization sensitivity | Diagnose execution, conservation and changes in numerical results; do not define publication agreement |

## 3. Material and diffusion-couple results

### Steps1_1–1_2: reusable material data

Step1_1 provides three original phase energies and two simplified energies,
with first and second composition derivatives. Its saved source audit reports
maximum absolute unary error of 5.82e−11 J/mol in MOOSE, and maximum phase
energy/derivative error of 9.54e−6 J/m³ against the independent evaluator.
These are implementation comparisons, not a complete phase-diagram validation.
The [saved audit summary](step1_1_thermo/results/reverification/verification_summary.json)
contains the temperature branches and source hashes.

For Step1_2, one representative stored state is $c_\gamma=0.22$, $T=1100$ K:

| Calculated quantity | Value | Source / output |
| --- | --- | --- |
| U tracer diffusivity, $D_U^*$ | $2.209395\times10^{-13}\,\mathrm{m^2/s}$ | Li Table 2 evaluation |
| Zr tracer diffusivity, $D_{\mathrm{Zr}}^*$ | $1.347809\times10^{-14}\,\mathrm{m^2/s}$ | Li Table 2 evaluation |
| Gamma chemical mobility, $M_c^\gamma$ | $1.385429\times10^{-23}\,\mathrm{m^5/(J\,s)}$ | Conversion with the retained molar volume |

The [diffusion-coefficient table](step1_2_gamma_kinetics/results/diffusion_coefficients.csv)
contains all five stored states. The only independently extracted Li Fig. 2
readings currently present are [two points at 1100 K](step1_2_gamma_kinetics/reference/li_fig2_1100K.csv),
from panels 2a and 2c. They do not cover all temperatures, panel 2b, or the
alloy interaction terms. The full-figure work specified in the revised Plan
remains explicitly pending.

### Step1_3: single-phase gamma diffusion

The baseline duration is **120 h = 432000 s**, matching Li Fig. 5b. At the
three reported U fractions:

| U atom fraction | Digitized experimental position (µm) | Calculated position (µm) | Absolute difference (µm) |
| --- | --- | --- | --- |
| 0.1 | −184.97 | −145.13 | 39.84 |
| 0.5 | −6.91 | +7.61 | 14.52 |
| 0.8 | +279.83 | +219.61 | 60.23 |

The calculated 0.1-to-0.8 width is 364.74 µm versus 464.80 µm from the symbols,
a 100.06 µm shortfall. The middle crossing has the smallest of these three
position differences. No unequal location-dependent tolerance is used to
reinterpret them. See the [complete profile comparison](step1_3_gamma_couple/results/profile_comparison.png)
and [Boltzmann–Matano comparison](step1_3_gamma_couple/results/matano_comparison.png).
The earlier 180 h run is an archived exploratory case, not this baseline.
Li used Chevalier thermodynamics, whereas this case uses Quaini; that model
difference has not been isolated as the cause of the discrepancy.

### Step1_4: beta/gamma interface and mobility alternatives

The fitted-mobility case reaches 16.5 h. Its original source is Hirschhorn
(2020), Table 1:

| Quantity | Experiment | Paper calculation | PALM calculation |
| --- | --- | --- | --- |
| Interface position (µm) | 263 | 260 | 261.04 |
| Peak flux ($10^{-6}\,\mathrm{\mu m/s}$) | 40 | 41 | 40.22 |
| Effective beta diffusivity ($10^{-15}\,\mathrm{m^2/s}$) | 60 | 67 | 66.79 |
| Effective gamma diffusivity ($10^{-15}\,\mathrm{m^2/s}$) | 30 | 33 | 32.05 |

The second case replaces only the gamma mobility by Li's expression. Its
composition crossings at $c=0.08$, 0.12 and 0.16 differ from the corresponding
published Fig. 7 curve by 0.80, 0.34 and 0.67 µm. Both complete comparisons are
available as the [fitted-mobility figure](step1_4_beta_gamma_couple/results/baseline_comparison.png)
and [Li-gamma comparison](step1_4_beta_gamma_couple/results/dictra_comparison.png).
Because the first mobilities were fitted to this experiment, that case
reproduces a calibrated model rather than providing an independent prediction.

## 4. Radial fuel results

### Steps1_5–1_8: effect of each added model ingredient

All four DP-81 stages use an initially uniform Zr atom fraction of 0.22 and
the assumed 284 EFPD duration. Their baseline results are:

| Step | Temperature / kinetics | Center Zr atom fraction | Minimum Zr atom fraction | Gamma marker (µm) | Final center temperature (°C) |
| --- | --- | --- | --- | --- | --- |
| 1.5 | Prescribed temperature; chemical diffusion | 0.21762 | 0.19548 | 830.38 | 706.350, prescribed |
| 1.6 | Same prescribed temperature; add thermal migration | 0.25650 | 0.02694 | 780.53 | 706.350, prescribed |
| 1.7 | Coupled heat; unit kinetic modifiers | 0.25993 | 0.12046 | 819.05 | 706.768, calculated |
| 1.8 | Coupled heat; published modifiers | 0.44719 | 0.01376 | 836.76 | 701.711, calculated |

The gamma marker is the first outward crossing of $\phi=0.75$, applied to
both source and computed profiles; it is not the radius where gamma vanishes.
The alpha/beta marker is the equal-fraction location. These definitions are
descriptive ways to compare diffuse profiles, not agreement thresholds.

Steps1_5–1_6 omit parts of Hirschhorn's full coupled calculation, so their
Fig. 3 differences must be read alongside that scope. Step1_6's zero-thermal
control reconnects it to Step1_5. Step1_7 calculates the heat history and gives
a center-temperature maximum of 740.87 °C at 0.75 at.% burnup. Its final
minimum Zr fraction is 0.12046 at 850.64 µm, versus 0.09416 at 980.96 µm in
the digitized Fig. 3 prediction.

The complete per-stage figures are [Step1_5](step1_5_kks_prescribed_T/results/comparison.png),
[Step1_6](step1_6_thermotransport/results/comparison.png),
[Step1_7](step1_7_heat/results/comparison.png), and
[Step1_8](step1_8_dp81/results/comparison.png). Their tables and summaries
are in each step's `results/` directory; the table above is an index to those
saved results, not a new simulation or combined fit.

Step1_8 uses Hirschhorn (2019), Table 2:

| Published factor and physical role | Value | Implemented use |
| --- | --- | --- |
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722 | Enters both beta chemical and thermal mobilities |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981 | Main interpretation scales gamma chemical and thermal mobilities together |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | Multiplies the beta heat term |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | Additional multiplier of the gamma thermal term |

The paper labels 9.981 as a gamma chemical-mobility modifier. Shared atomic
scaling is therefore an explicit interpretation, not an unqualified literal
transcription. Step1_8 also stores a complete chemical-only alternative: its
center Zr fraction is 0.25511 instead of 0.44719. Both are shown in the
[modifier-interpretation comparison](step1_8_dp81/results/gamma_interpretation_comparison.png).
The [four temperature profiles](step1_8_dp81/results/temperature_profiles.png)
and [all four effective-gamma-property panels](step1_8_dp81/results/effective_gamma_comparison.png)
provide the Fig. 6 and Fig. 7 comparisons. Both ordinary radial and RZ-weighted
averages are retained because the source does not specify its averaging weight.

### Steps1_8–1_9: DP-81 and DP-11

The two pins share the material model and published modifiers. DP-11 changes
surface temperature from 900.15 to 910.15 K, adopted linear heat rate from
24000 to 25000 W/m, and final burnup from 3.6 to 7.7 at.%. DP-81 uses 284 EFPD;
DP-11 uses the assumed scaling
$284(0.077/0.036)(24/25)=583.146667$ EFPD. Hirschhorn (2019) does not state
these simulation durations. Their simultaneous changes prevent attribution
of the pin difference to one factor alone.

| Pin | Final burnup (at.%) | Assumed duration (EFPD) | Center Zr | Minimum Zr | Center T (°C) | Gamma marker (µm) | Alpha/beta marker (µm) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DP-81 | 3.6 | 284.000000 | 0.44719 | 0.01376 | 701.711 | 836.76 | 1631.81 |
| DP-11 | 7.7 | 583.146667 | 0.52934 | 0.01224 | 707.473 | 990.48 | 1780.58 |

![DP-81 and DP-11 final profiles](step1_9_dp11/results/two_pin_comparison.png)

Hirschhorn (2019) Fig. 4 supplies optimized DP-81 profiles; Fig. 5 supplies
DP-11. Source predictions and resolved experimental symbols are compared
separately:

| Comparison | DP-81, Step1_8 | DP-11, Step1_9 |
| --- | --- | --- |
| Source gamma marker (µm) | 923.72 | 1034.60 |
| Calculated gamma marker (µm) | 836.76 | 990.48 |
| Calculated − source gamma marker (µm) | −86.97 | −44.12 |
| Zr radial RMS difference from source prediction | 0.04261 | 0.04924 |
| Relative source-curve $L_2$ | 0.13330 | 0.13447 |
| Resolved PIE symbols | 130 | 118 |
| PIE point RMSE (atom fraction) | 0.05446 | 0.07981 |

These norms use each source trace's own coverage, not an identical domain.
The PIE counts are graphically resolved subsets, not recovered original
measurement files. Source minima are nearly flat; each step reports their
extent rather than treating one sampled argmin as a uniquely measured position.
DP-11's temperature radial RMS difference from its source prediction is
0.868 K. The interface and depleted-region displacements remain visible in
the [complete Fig. 5 comparison](step1_9_dp11/results/comparison.png).

## 5. DP-81 mesh and time-step studies

Step1_9's mesh series changes 500 → 1000 → 2000 elements while keeping the
maximum time step at 100000 s. Its time-cap series changes
100000 → 50000 → 25000 s with 1000 elements. Both keep the initial step at
10 s. The earlier Step1_8 paired refinement uses 2000 elements, a 50000 s cap
and a 5 s initial step and is listed separately. Original baseline and paired
outputs are read only; new runs and all new analyses belong to Step1_9.

| Case | Elements | Maximum step (s) | Initial step (s) | Accepted steps | Center Zr | Gamma marker (µm) | Maximum phase field |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `mesh_500` | 500 | 100000 | 10 | 338 | 0.44718940 | 836.71786 | 1.00274699 |
| `baseline` | 1000 | 100000 | 10 | 365 | 0.44718850 | 836.75619 | 1.00274074 |
| `mesh_2000` | 2000 | 100000 | 10 | 436 | 0.44718879 | 836.81861 | 1.00273911 |
| `time_half` | 1000 | 50000 | 10 | 566 | 0.44717043 | 836.79647 | 1.00339168 |
| `time_quarter` | 1000 | 25000 | 10 | 1009 | 0.44716607 | 836.87132 | 0.99999884 |
| `paired_refinement` | 2000 | 50000 | 5 | 634 | 0.44717121 | 836.81852 | 0.99999884 |

![Independent DP-81 mesh/time studies](step1_9_dp11/results/dp81_studies/independent_studies.png)

Mesh-series maximum Zr differences decrease from 0.009554 (500 to 1000 elements)
to 0.006732 (1000 to 2000). The time-cap sequence is not monotonic: the adjacent
maximum Zr difference is 0.005358 for 100000 to 50000 s, then 0.010200 for
50000 to 25000 s. The largest Zr/phase differences occur near the depleted
region's outer edge, around 1295–1302 µm.

The transient phase overshoot persists in the mesh series and is larger at
the 50000 s cap. No overshoot is recorded at the 25000 s cap or in the earlier
paired refinement. This does not establish a convergence order or show that
mesh refinement alone removes the overshoot. Separate gamma-marker positions
span 836.72–836.87 µm, while the source marker is 923.72 µm. The source-position
difference remains larger than these numerical marker changes, while other
parts of the profile retain the sensitivities described above. Maximum relative
mass changes for these cases remain below 8.0e−15.

Adaptive accepted time sequences differ between cases. These are studies of
separately varied controls, not strictly isolated spatial and temporal errors.
DP-11 was run with the baseline mesh/time controls; the DP-81 studies do not
measure DP-11 discretization error. Detailed differences are in
[the study table](step1_9_dp11/results/dp81_studies/comparison.csv) and
[adjacent-case comparisons](step1_9_dp11/results/dp81_studies/pairwise_differences.csv).

## 6. Assumptions, limitations and unfinished work

| Item | Current treatment / implication |
| --- | --- |
| Step1_2 expanded source check | The Plan requires complete Li Fig. 2a–c curves across their visible temperature ranges. Only two 1100 K source readings are stored. The expanded comparison is pending; no Step1_2 files were altered in this documentation revision. |
| Step1_3 profile discrepancy | The 120 h calculated width is 21.53% smaller than the digitized experimental width. The archived 180 h exploration does not replace the published-time baseline. |
| Simplified free energies | The combined alpha/beta correction $24T-23500$ J/mol follows Jung (2025) and Wen (2022); gamma weighting and Redlich–Kister powers follow Quaini. These are disclosed source interpretations. |
| Thermal sign and gamma subtraction | PALM's stated flux convention and the adopted Mohanty subtraction are retained. Their relation to Hirschhorn's printed equations is explained in Steps1_6–1_8 and the Plan. |
| Gamma modifier | Shared gamma scaling is the main interpretation; the complete chemical-only alternative is saved in Step1_8. Neither establishes the authors' unpublished implementation uniquely. |
| Linear power | Adopted 24000 / 25000 W/m for DP-81 / DP-11; the paper prints 240 / 250 W/m. The unit interpretation is recorded rather than hidden as a fitted change. |
| Duration and initialization | DP-81 284 EFPD, scaled DP-11 time, linear burnup history and fresh-fuel thermal/KKS equilibrium are explicit assumptions. |
| Fig. 3 and Fig. 6 comparisons | Reduced Steps1_5–1_6 do not contain all Fig. 3 physics. Step1_7 has unit modifiers while Fig. 6 is optimized. Step1_8 supplies the optimized comparison. |
| Graphical source precision | Line thickness, occlusion, extraction gaps, finite-area microprobe sampling and azimuthal scatter limit inference. Stored crossing brackets and overlays expose these limitations; reading estimates are not experimental error bars. |
| Numerical sensitivity | DP-81 time-cap differences are nonmonotonic and overshoot depends on numerical controls. A formal convergence order and a separate DP-11 refinement study have not been established. |
| Coverage beyond these cases | The remaining sensitivity-analysis figures of Hirschhorn (2019) are not all reconstructed here. Explicit porosity/sodium and irradiation-enhancement models belong to later parts of the project. |

Scientific agreement is left to the reader using the results, source curves
and discrepancies. Solver tolerances, conservation checks, incomplete-output
guards and regression checks concern implementation or data integrity; they
are not publication-agreement criteria. Legacy step documents and historical
assessment records remain available, but this overview does not adopt their
earlier reproduction-success labels.

## 7. Directory and data guide

`ReadMe.md` is the single Part 1 entry document. The former upper-case
`README.md` contained only a placeholder; its title and purpose are incorporated
here. The step directory names below remain unchanged.

| Location | Role and contents |
| --- | --- |
| `step1_1_thermo/` | Active original/simplified energy preparation and unary checks |
| `step1_2_gamma_kinetics/` | Active Li gamma coefficient implementation and limited source check |
| `step1_2_gamma_kinetics_bk/` | Historical backup, not another active reproduction step |
| `step1_3_gamma_couple/` | Active 120 h single-phase couple; separate archived 180 h exploration |
| `step1_4_beta_gamma_couple/` | Two beta/gamma mobility cases |
| `step1_5_kks_prescribed_T/` | Prescribed-temperature chemical-diffusion baseline |
| `step1_6_thermotransport/` | Thermal migration, zero-thermal control and refinement |
| `step1_7_heat/` | Coupled heat baseline, stationary heat checks and refinement |
| `step1_8_dp81/` | Published modifiers, alternative interpretation, Fig. 4/6/7 comparisons and refinement |
| `step1_9_dp11/` | DP-11, Fig. 5 comparison, two-pin tables and independent DP-81 studies |

For Steps1_4 onward, `reference/` stores source coordinates and provenance;
`results/` contains raw solver output, analysis tables, figures and logs;
`scripts/` separates extraction, preparation, execution, analysis and plotting;
`tests/` contains available automated checks. The MOOSE `.i` files remain at
the step root, with shared input blocks under `inputs/` where applicable.
`summary.json` contains diagnostics and comparison values, while final-profile
and comparison CSVs retain the numerical data behind the plots.

Steps1_1–1_3 retain their earlier root-level Python layout under the explicit
migration exception. This documentation revision does not move or edit them.
Historical folders such as `archive_180h_before_audit/`,
`archive_tolerances_2026_11_06/` and `archive_before_script_layout_2026_11_06/`
preserve earlier runs or reports; they are not the active baseline outputs.
Generated CSVs, figures and logs may be ignored by the repository's Git rules;
their presence in the current workspace is distinct from inclusion in a commit.

## 8. Script reference and usage

The Part 1 root maintains no executable scripts. The following table points
to the owning step's program documentation, including libraries, tests,
inputs, outputs and APIs. Commands below are run **from the named step
directory** in the existing `moose` conda environment, with the built
`palm-opt` available. Extraction additionally requires the local source PDFs
and the tools documented by the step, such as `pdftocairo`.

| Step / script reference | Entry points and roles | Command / workflow |
| --- | --- | --- |
| [1.1 documentation](step1_1_thermo/ReadMe.md) | `free_energies.py` evaluates energies and derivatives; `run.py` runs material/source checks and writes `results/` | `conda run --no-capture-output -n moose python -B run.py --verify-unaries`; the step ReadMe records its MPI environment setup |
| [1.2 documentation](step1_2_gamma_kinetics/ReadMe.md#6-how-to-use-the-result) | `gamma_mobilities.py` supplies `tracer_diffusivities(c,T)` and `evaluate(c,T,vm)` to later steps; `digitize.py` extracts the two existing source points; `run.py` writes material and diffusion tables | `conda run --no-capture-output -n moose python -B run.py`; source extraction is the separate `python -B digitize.py` command in the same environment |
| [1.3 documentation](step1_3_gamma_couple/ReadMe.md#reproduce-the-calculation-and-comparison) | `digitize.py` prepares source data; legacy `run.py` executes the solver and calls `analyze.py`, which also creates figures; `test_analyze.py` checks duration, profile selection and position-error reporting | `conda run --no-capture-output -n moose python -B run.py --check-resolution`; `python -B analyze.py` in that environment reanalyzes existing raw results and plots them; tests: `conda run --no-capture-output -n moose python -B -m unittest test_analyze -v` |
| [1.4 script catalogue](step1_4_beta_gamma_couple/ReadMe.md#scripts-purpose-and-usage) | Separate digitization, thermodynamic preparation, two-case execution, analysis and plotting | `scripts/run.py`, then `scripts/analyze.py`, then `scripts/plot.py` |
| [1.5 script catalogue](step1_5_kks_prescribed_T/ReadMe.md#9-scripts-purpose-and-usage) | Separate source/temperature preparation, execution, analysis, plotting and data-integrity tests | Run / analyze / plot support `--refine` |
| [1.6 script catalogue](step1_6_thermotransport/ReadMe.md#8-scripts-purpose-and-usage) | Separate extraction, execution, diagnostics, kinetics, analysis, plotting and tests | Run / analyze / plot support `--zero-thermal --refine`; material probes are a separate mode |
| [1.7 script catalogue](step1_7_heat/ReadMe.md#7-script-reference-and-reproducible-usage) | Adds the heat library, heat controls and coupled Jacobian check | Run / analyze / plot support `--refine`; execution modes `--checks-only` and `--jacobian-only` are separate |
| [1.8 script catalogue](step1_8_dp81/ReadMe.md#8-script-reference-and-usage) | Adds source-curve modules, effective gamma analysis and modifier-interpretation controls | Run baseline/refinement with `--refine`; execute alternative with `--literal-only`; analyze / plot with `--refine --literal` |
| [1.9 script catalogue](step1_9_dp11/ReadMe.md#8-script-reference-and-usage) | Adds pin/case configuration, independent comparison norms and DP-81 study execution | Run DP-11 normally; run separate studies with `--studies`; analyze / plot with `--studies` |

For Steps1_4 onward, the usual order is source extraction if needed, execution,
analysis, then plotting. Execution may prepare initial conditions; it does not
silently extract source data or produce analysis/figures. The detailed
catalogues give exact commands for every maintained module and test, and
identify library-only helpers and callers. Later analyses may need earlier
saved outputs as documented there. There is no root-level command that reruns
all steps automatically.

For the preserved library interfaces, run the following from Step1_1 or
Step1_2 respectively. They return values without running MOOSE or writing
result tables; the importing preparation/kinetics modules in later steps
use these same APIs:

```bash
conda run --no-capture-output -n moose python -B -c "from free_energies import evaluate; print(evaluate('simplified_gamma', .22, 950))"
conda run --no-capture-output -n moose python -B -c "from gamma_mobilities import tracer_diffusivities; print(tracer_diffusivities(.22, 1100))"
```

For example, the complete Step1_9 workflow from the Part 1 directory is:

```bash
cd step1_9_dp11
conda run --no-capture-output -n moose python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py
conda run --no-capture-output -n moose python -B scripts/run.py --studies
conda run --no-capture-output -n moose python -B scripts/analyze.py --studies
conda run --no-capture-output -n moose python -B scripts/plot.py --studies
```

Skip extraction when stored references exist. Full Step1_9 study analysis
requires the existing Step1_8 baseline and paired-refinement raw outputs.

To regenerate figures from **existing analyzed data**, run just the applicable
command below from that step directory. These commands do not rerun MOOSE or
extract references:

| Step | Plot-only command |
| --- | --- |
| 1.4 | `conda run --no-capture-output -n moose python -B scripts/plot.py` |
| 1.5 | `conda run --no-capture-output -n moose python -B scripts/plot.py --refine` |
| 1.6 | `conda run --no-capture-output -n moose python -B scripts/plot.py --zero-thermal --refine` |
| 1.7 | `conda run --no-capture-output -n moose python -B scripts/plot.py --refine` |
| 1.8 | `conda run --no-capture-output -n moose python -B scripts/plot.py --refine --literal` |
| 1.9 | `conda run --no-capture-output -n moose python -B scripts/plot.py --studies` |

The optional flags require the corresponding saved analysis. If only raw
outputs exist, run that step's `scripts/analyze.py` with the matching flags
first. Steps1_1–1_2 are material-table workflows; Step1_3 retains its combined
legacy analysis/plotting operation, described in its linked ReadMe.
