# Step 1.5 — KKS phases under a prescribed radial temperature

**The 284-EFPD reduced-model run is implemented and passes its numerical and
local-equilibrium checks. Three of four planned Figure 3 comparisons pass.**
The gamma boundary marker is at 830.38 µm, versus 950.77 µm in Hirschhorn's
full-model figure, outside the planned ±60 µm tolerance. This discrepancy is
retained; the material parameters have not been adjusted to match the figure.

[Comparison plot](results/comparison.png) · [Numerical report](results/summary.json)
· [Final profile](results/final_profile.csv)

## 1. What this step adds, and what the result is for

Step1_4 tested a moving beta/gamma interface in an isothermal diffusion couple.
This step switches to the DP-81 fuel geometry and Hirschhorn's simplified
alpha/beta/gamma model. It uses the checked thermodynamics from step1_1 and the
Li gamma mobilities from step1_2. Alpha and beta share one free-energy function;
temperature distinguishes their kinetic contributions. There is one evolving
phase variable, not three independent phase equations.

The temperature decreases from the fuel center to the surface and stays fixed.
Composition and the phase field evolve for 284 effective full-power days
(EFPD). There is no heat-conduction solve or explicit thermotransport term.
This provides the baseline for step1_6, which will add thermotransport using the
same prescribed temperature, and step1_7, which will introduce thermal feedback.

A fixed temperature profile does **not** imply zero chemical diffusion. The
chemical potential depends on local temperature and composition. Its spatial
gradient can therefore drive redistribution even when the explicit Soret
mobility is zero.

## 2. Sources: why they are used and the actual data taken

| Source and location | Why it is needed | Adopted data or formula |
| --- | --- | --- |
| [Hirschhorn 2019](../../../../doc/paper_Hirschhorn_2019), §2.1, Eqs. (1)–(15), pp. 145–146 | Defines the target phase-field model | KKS constraints, interpolation, barrier, phase mobility, interface parameters, and chemical-mobility mixture |
| Hirschhorn Eqs. (18)–(19), p. 146; checked step1_1 energies | Supplies the simplified thermodynamics used in the radial fuel model | The two molar-energy functions in §4, with the already documented Plan.md corrections |
| Hirschhorn §2.2–3, pp. 147–148 | Defines DP-81 geometry and numerical setup | Radius 2170 µm; 1000 radial elements; surface 627 °C; zero-flux composition boundaries |
| Hirschhorn Fig. 3, p. 148 / PDF page 6 | Supplies the prescribed temperature and the plan's phase comparison curves | Grey dashed temperature curve; blue alpha, green beta, purple gamma curves; extraction described below |
| Hirschhorn Eq. (14), p. 146, citing Hofman et al. [12] | Supplies alpha/beta chemical diffusion rates | The four Arrhenius constants in the parameter table below |
| Hirschhorn Eq. (15), citing Li et al. [37]; [step1_2](../step1_2_gamma_kinetics/ReadMe.md) | Supplies gamma diffusion kinetics | Li's two atomic mobilities and their chemical-mobility conversion; all twelve original Li expressions are reproduced in step1_2 |
| [Jung 2025](../../../../doc/paper_Jung_2025), PDF p. 5, citing Hofman et al. (1996) | Hirschhorn does not state its simulated duration | Approximately 284 EFPD for DP-81, adopted by Plan.md as the physical duration; this is not a reported Hirschhorn simulation time |

The grey temperature and colored phase curves are **Hirschhorn's calculated
full-model results**. The black stars in Fig. 3 are experimental Zr composition
measurements; they are not phase-fraction or temperature measurements and are
not used as targets here. The Hofman duration and diffusion constants are used
through the cited papers, without claiming a separate audit of Hofman's raw data.

| Parameter | Adopted value | Meaning/source |
| --- | --- | --- |
| Initial Zr atom fraction | 0.22 | Hirschhorn §4; the initial state is spatially uniform in composition |
| Radius | 2170 µm | Hirschhorn §3 |
| Duration | 24537600 s = 284 EFPD | Jung's quotation of Hofman; Plan.md choice |
| Reference molar volume | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | Hirschhorn p. 145; replaces step1_4's different volume convention |
| Interface parameter $\ell$ | 500 µm | Hirschhorn p. 146 |
| Interface energy $\sigma$ | $0.5\,\mathrm{J/m^2}$ | Hirschhorn p. 146 |
| Phase mobility $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Hirschhorn p. 145 |
| Gradient coefficient $\kappa=3\ell\sigma$ | $7.5\times10^{-4}\,\mathrm{J/m}$ | Hirschhorn Eq. (11) |
| Barrier height $W=6\sigma/\ell$ | $6000\,\mathrm{J/m^3}$ | Hirschhorn Eq. (12); named `barrier_value` to distinguish it from chemical-potential variable `w` |
| Alpha diffusion prefactor | $2.0\times10^{-7}\,\mathrm{m^2/s}$ | Hirschhorn Eq. (14) text |
| Alpha activation energy | 170000 J/mol | Same source |
| Beta diffusion prefactor | $5.7\times10^{-5}\,\mathrm{m^2/s}$ | Same source |
| Beta activation energy | 180000 J/mol | Same source |
| Alpha/beta switch temperature | 935.15 K = 662 °C | Hirschhorn Eq. (3) text |
| Gamma mixing reference temperature | 1010 K | Simplified energy, Hirschhorn Eq. (19) |
| Chemical-mobility divisor | 5 | Hirschhorn p. 146: compensation for stronger driving forces introduced by simplified energies |
| Optimization modifiers | All 1 | Pre-optimization baseline; the later 9.981 and 2.722 factors are not used |

## 3. Original temperature data and reconstruction

[digitize.py](digitize.py) extracts the original 1033 × 762 raster embedded on
PDF page 6. [The extracted figure](reference/hirschhorn_fig3.png) and
[the pixel overlay](reference/digitization_overlay.png) retain the source and
selected points. Color thresholds select the phase curves. Grey pixels select
the temperature dashes; grey edges within three pixels of dark experimental
symbols are rejected to avoid confusing the stars with temperature data.

Axis calibrations use these tick centers in the original raster:

| Axis | Pixel coordinates | Physical tick values |
| --- | --- | --- |
| Radius, column | 141, 316.5, 493, 668.5, 844.5 | 0, 500, 1000, 1500, 2000 µm |
| Phase fraction, row | 15.5, 124, 232, 340.5, 448.5, 556 | 1, 0.8, 0.6, 0.4, 0.2, 0 |
| Temperature, row | 76, 202.5, 329, 455.5 | 700, 680, 660, 640 °C |

The complete **498 retained temperature pixel readings**, with their original
coordinates, are in
[fig3_temperature_pixels.csv](reference/fig3_temperature_pixels.csv). Phase
readings are in `reference/fig3_alpha.csv`, `fig3_beta.csv`, and
`fig3_gamma.csv`. Estimated reading uncertainties are 0.5 K, 5 µm, and 0.01
phase fraction; these are digitization estimates, not experimental error bars.

Direct interpolation of individual dashes produced artificial composition
ripples because diffusion responds to gradients of chemical potential. We
therefore reconstruct a smooth profile using a constrained even quartic,
fitted **only to the retained temperature pixels**:

$$

T(r)=900.15+a\left[1-\left(\frac{r}{r_0}\right)^2\right]
+b\left[1-\left(\frac{r}{r_0}\right)^4\right],
\qquad r_0=0.002170\,\mathrm{m},
\quad a=74.82323447291938\,\mathrm{K},
\quad b=4.526984207737838\,\mathrm{K}.

$$

This enforces zero slope at the center and the text's exact 627 °C surface
condition. It gives 706.3502 °C at the center. Its RMS deviation from the
retained pixels is 0.1707 K and the maximum is 0.6010 K, below the stated 1 K
reconstruction tolerance. This tolerance includes smoothing error in addition
to pixel-reading error. No phase boundary, composition result, mobility, or
free-energy parameter enters the reconstruction.

| Radius (µm) | Source temperature (°C, approximately) | Imposed smooth temperature (°C) |
| --- | --- | --- |
| 0 | 706.482 | 706.350 |
| 500 | 702.229 | 702.365 |
| 1000 | 690.087 | 690.256 |
| 1500 | 669.787 | 669.565 |
| 2170 | 627 from §2.2 text | 627 |

The interior source entries interpolate retained pixels; the surface value is
from the paper's text. The outermost retained pixel lies at 2157.76 µm, so no
measured pixel is claimed at exactly 2170 µm.
[temperature_smoothing.json](reference/temperature_smoothing.json) stores the
coefficients and residuals. [temperature.csv](reference/temperature.csv) samples
the reconstructed curve. Initialization evaluates the quartic at every mesh
node; `T` is then a fixed linear finite-element AuxVariable.

## 4. Equations actually solved

The variables are total Zr atom fraction $c$, gamma order parameter $\phi$,
phase concentrations $c_{\alpha\beta}$ and $c_\gamma$, and chemical-potential
density $w$. Temperature is prescribed. With $r$ as radial distance:

$$

\frac{\partial c}{\partial t}
=\frac{1}{r}\frac{\partial}{\partial r}
\left(rM_c\frac{\partial w}{\partial r}\right),
\qquad
c=(1-h)c_{\alpha\beta}+hc_\gamma,
\qquad
w=\frac{\partial f_{\alpha\beta}}{\partial c_{\alpha\beta}}
=\frac{\partial f_\gamma}{\partial c_\gamma}.

$$

$$

\frac{\partial\phi}{\partial t}
=-L\left\{h'(\phi)\left[f_\gamma-f_{\alpha\beta}-w(c_\gamma-c_{\alpha\beta})\right]
+Wg'(\phi)-\frac{\kappa}{r}\frac{\partial}{\partial r}
\left(r\frac{\partial\phi}{\partial r}\right)\right\},
\qquad h=\phi^3(6\phi^2-15\phi+10),\quad g=\phi^2(1-\phi)^2.

$$

The natural boundary conditions give zero composition flux and zero normal
phase-field gradient at the center and surface. `coord_type = RZ` supplies the
radial integration weight automatically. The density energies are
$f_i=G_i/V_m$, where the active molar functions inherited from step1_1 are:

$$

G_{\alpha\beta}(c,T)=(1-c)G^{\alpha\text{-U}}(T)
+c\left[38000+G^{\alpha\text{-Zr}}(T)\right]
+RT\left[(1-c)\ln(1-c)+c\ln c\right]
-7000c(1-c)+24T-23500.

$$

$$

G_\gamma(c,T)=(1-c)G^{\gamma\text{-U}}(T)+cG^{\beta\text{-Zr}}(T)
+RT_{\mathrm{ref}}\left[(1-c)\ln(1-c)+c\ln c\right]
+c(1-c)\left[28369.0639-14.741714T_{\mathrm{ref}}
+4992.02639(1-2c)+2609.10711(1-2c)^2\right],
\qquad T_{\mathrm{ref}}=1010\,\mathrm{K}.

$$

The SGTE unary functions and their original coefficients are inherited from
[step1_1](../step1_1_thermo/ReadMe.md) and its source audit; no new unary data
are introduced. The input includes both alpha-U branches at 955 K and the
low-temperature gamma-U branch below 1049 K. All unary terms use actual $T$;
only gamma mixing terms use $T_{\mathrm{ref}}$. `thermodynamics.py` checks its
vectorized energy and derivatives against step1_1 at the endpoints and on both
sides of 955 K. Its supported temperature interval for this case is 900–1000 K.

The alpha/beta switch and the plotted phase quantities are:

$$

h_{\alpha\beta}=\frac12\left[1+\tanh\left(\frac{T-935.15}{2}\right)\right],
\qquad \eta_\alpha=(1-h_{\alpha\beta})(1-\phi),
\quad \eta_\beta=h_{\alpha\beta}(1-\phi),
\quad \eta_\gamma=\phi.

$$

Here the temperatures in the switch are numerical kelvin values. As in
Hirschhorn, the plotted gamma field is $\phi$, while **the KKS composition
partition uses $h(\phi)$**. Substituting $\phi$ directly into the lever rule
would initialize a different composition distribution.

Chemical mobility follows Hirschhorn Eqs. (13)–(15):

$$

M_c=\frac{(1-h)\left[(1-h_{\alpha\beta})M_c^\alpha
+h_{\alpha\beta}M_c^\beta\right]+hM_c^\gamma}{5},
\qquad
M_c^i=\frac{c_{\alpha\beta}V_m}{RT}\widetilde D_0^i
\exp\left(-\frac{Q_i}{RT}\right)\quad(i=\alpha,\beta).

$$

$$

M_c^\gamma=V_m c_\gamma(1-c_\gamma)
\left[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}\right],
\qquad \beta_i=\frac{1}{RT}\exp\left(\frac{Q_i^{\mathrm{Li}}(c_\gamma,T)}{RT}\right).

$$

The complete Li expressions are unchanged from
[step1_2's original-data table](../step1_2_gamma_kinetics/ReadMe.md#3-original-diffusion-formulas-and-coefficients)
and are copied into the AD material blocks in `step1_5.i`. Alpha/beta use their
phase concentration in the dilute formula, not total $c$. The combined mobility
has units $\mathrm{m^5/(J\,s)}$; the factor 1/5 applies to all three chemical
contributions. There is no `M_T` property or thermal-migration kernel here.

## 5. Initialization and numerical choices

At each node, `thermodynamics.py` solves the common-tangent equations for the
two simplified energies:

$$

f'_{\alpha\beta}(c_a,T)=f'_\gamma(c_g,T)=\mu,
\qquad
f_{\alpha\beta}(c_a,T)-\mu c_a=f_\gamma(c_g,T)-\mu c_g.

$$

Equal slopes enforce equal diffusion potentials. Equal intercepts additionally
remove the thermodynamic driving force to convert one phase into the other;
equal slopes alone do not establish two-phase equilibrium. The lever rule is:

$$

h_{\mathrm{eq}}=\operatorname{clip}\left(\frac{0.22-c_a}{c_g-c_a},0,1\right),
\qquad \phi_0=h^{-1}(h_{\mathrm{eq}}).

$$

The clipping selects the appropriate single-phase state outside a two-phase
tie-line; it does not clip evolved numerical solutions. After setting $\phi_0$,
we solve the two KKS constraints again to initialize the actual phase
concentrations and $w$. This also defines the absent-phase concentration at
pure-gamma nodes consistently. Initial $c$ remains exactly 0.22 everywhere.
The initialized local equilibrium does not include interface-gradient energy,
so an initial phase-field relaxation is expected.

The baseline uses 1000 first-order elements, BDF2 time integration, Newton with
MUMPS LU, and adaptive time steps up to 100000 s. Phase-composition dampers keep
logarithm arguments positive during Newton iteration. The initial time step is
10 s. A 1-s startup trial produced a temporary $\phi$ overshoot of 0.00198 near
the endpoint of the initialized gamma region; a short 10-s startup check removed
it, and the completed baseline has no overshoot. No mass lumping, clipping,
barrier alteration, or change to the initial lever rule was used. Both starting
steps lie within Hirschhorn's stated time-step interval of 1–100000 s.

## 6. Results, checks, and interpretation

The four figure targets were fixed from the source before running the model.
For a reproducible diffuse-interface position, the gamma marker is the first
outward crossing of $\phi=0.75$, applied identically to the source and simulation.
It is a transition marker, not a claim that gamma disappears there. The
alpha/beta marker is $\eta_\alpha=\eta_\beta$. The remaining two targets sample
the mixed zones away from the transitions.

| Fig. 3 comparison | Digitized paper | Step1_5 | Planned tolerance | Result |
| --- | --- | --- | --- | --- |
| Gamma marker (µm) | 950.77 | 830.38 | ±60 | FAIL |
| Alpha/beta crossover (µm) | 1640.47 | 1642.44 | ±60 | PASS |
| $\phi$ at 1250 µm | 0.45854 | 0.46426 | ±0.05 | PASS |
| $\phi$ at 1900 µm | 0.41692 | 0.41178 | ±0.05 | PASS |

The original Plan.md estimates of approximately 960 and 1640 µm are replaced
by these explicitly digitized markers. No tolerances were enlarged to turn a
failed comparison into a pass.

| Reduced-model check | Baseline result | Requirement |
| --- | --- | --- |
| End time | 24537600 s | 284 EFPD |
| Relative radial mass error | $5.55\times10^{-15}$ | Below $10^{-6}$ |
| Fixed-temperature change | 0 K | Below $10^{-10}\,\mathrm{K}$ |
| Maximum phase overshoot over the entire run | 0 | At most $10^{-6}$ |
| Final Zr atom-fraction range | 0.19548–0.28403 | Inside (0, 1) |
| Maximum local lever-rule discrepancy in $\phi$ | 0.0003341 | At most 0.02 away from zone boundaries |
| Maximum normalized assembled KKS residual | $9.32\times10^{-12}$ | Below $10^{-8}$ |

The mass check uses $2\pi r$ weighting. The initial integral is
$0.22\pi r_0^2=3.254558042227576\times10^{-6}\,\mathrm{m^2}$ per unit axial length.
`analyze.py` independently reconstructs that integral and the weak KKS residuals
with the same two-point element quadrature. Pointwise nodal discrepancies are
reported separately: maximum partition discrepancy is approximately
$8.35\times10^{-5}$ and potential discrepancy is 0.0255 J/mol. They are not the
assembled finite-element constraint residuals.

For the local-equilibrium check, the common tangent and lever rule are evaluated
at the **final local composition and temperature**. Nodes within 250 µm of the
gamma marker (half the interface parameter) and within 50 µm of the alpha/beta
switch are excluded. The remaining 725 nodes satisfy the planned 0.02 limit.
The grey bands in the comparison plot show those exclusions.

The targeted refinement uses 2000 elements, an initial step of 5 s, and a
maximum step of 50000 s, and also reaches 284 EFPD. Both runs pass the
reduced-model checks. The comparison is recorded in
[refinement_comparison.json](results/refinement_comparison.json):

| Refinement comparison | Difference from the baseline |
| --- | --- |
| Gamma marker | +0.00162 µm |
| Alpha/beta crossover | +0.00027 µm |
| Maximum Zr profile difference at coarse-grid nodes | $9.55\times10^{-5}$ |
| Maximum gamma phase-field difference at coarse-grid nodes | $1.54\times10^{-4}$ |
| Refined relative mass error | $6.44\times10^{-15}$ |

These changes are much smaller than the 120.39 µm gamma-marker discrepancy,
so this mesh/time-step refinement does not resolve it. This targeted check
does not replace the planned convergence study at the end of Part 1.

Fig. 3 includes the explicit thermal flux and a changing temperature history,
whereas this step does not. That difference in scope makes a direct full-model
match an unsuitable prerequisite for the reduced baseline. It does not establish
which omitted term or modeling assumption accounts for the whole discrepancy;
the later steps must test that. The result still fails the plan's original
numerical comparison, as recorded above. Its intended use is a checked
reduced-model baseline, not a validated reproduction of the whole Figure 3
calculation.

## 7. Decisions relative to the paper and Plan.md

| Issue | Adopted treatment and reason |
| --- | --- |
| Printed alpha/beta switch | Retain Plan.md's corrected $[1+\tanh((T-935.15)/2)]/2$. The printed $1-\tfrac12\tanh$ is not bounded between 0 and 1 and gives the wrong ordering of the phases. |
| Printed Eq. (18) offset | Retain the checked step1_1 / Plan.md choice $24T-23500$, replacing $-29.333333T+24106.6667$. The plan documents the phase-diagram conflict and the form printed by later Wen/Jung models. This step does not refit it. |
| Printed Eq. (19) | Retain $cG^{\beta\text{-Zr}}$ and the Redlich–Kister factors $(1-2c)$ and $(1-2c)^2$ from step1_1, rather than the inconsistent printed terms. |
| Directly digitized temperature as input | Reconstruct a smooth quartic from the original retained pixels. Raw interpolation introduced nonphysical raster-scale forcing; the data, reconstruction coefficients, and errors are preserved. |
| Initial time step | Use 10 s after the documented startup comparison, preserving the governing equations and initial composition. |
| Full-model Figure 3 as a pass requirement for step1_5 | Keep and report the original comparison, including the failed gamma marker. Judge numerical correctness separately; defer full-physics reproduction to the later steps that include thermotransport and evolving temperature. |
| One-page ReadMe limit | Include the source data, equations, conventions, and observed discrepancy so the result is understandable and reviewable. |

The 2026-11-02 audit incorporated these decisions and their reasons into the shared
[Plan.md](../../../../doc/Plan.md), and reran both meshes. It also corrected final
profile selection: analysis now uses the output index from the completed time
history, records the selected filename, and checks its mesh against initialization.
An unrelated profile with a newer modification time cannot replace that output.

## 8. Run and reuse

From this directory, using the existing PALM executable and `moose` environment:

```bash
conda run --no-capture-output -n moose python -B run.py
```

For the targeted refinement, use twice as many elements and half the maximum
time step (initial step 5 s):

```bash
conda run --no-capture-output -n moose python -B run.py --refine
```

To reanalyze completed runs, add `--analyze-only`; combine it with `--refine` to
also compare the completed refined result. To regenerate the original figure
extraction and prescribed profile, run:

```bash
conda run --no-capture-output -n moose python -B digitize.py
```

**`run.py` exits with status 1 while the Figure 3 gamma-marker comparison fails.**
This is deliberate reporting of the unmet criterion, not an incomplete time
integration. `results/summary.json` separately records the completed end time,
`model_checks_passed`, and `paper_comparisons_passed`.

| File or output | Intended use |
| --- | --- |
| `step1_5.i` | Complete radial KKS input; starting point for step1_6 |
| `thermodynamics.py` | Checked energies, common tangents, and initialization |
| `digitize.py`, `reference/` | Original source artwork, extracted data, and prescribed-temperature reconstruction |
| `run.py` | Initialize, run, analyze, and optionally refine |
| `analyze.py` | Reconstruct mass/KKS checks, compare source targets, and plot results |
| `results/initial_conditions.csv` | Initial total/phase compositions, phase field, potential, and temperature |
| `results/final_profile.csv` | Final fields in a readable table |
| `results/comparison.png`, `results/comparison.pdf` | Standalone scientific comparison plots |
| `results/prescribed_T.e` | Exodus output for inspection in ParaView |
| `results/refinement/`, `results/refinement_comparison.json` | Targeted numerical-sensitivity check |
| `results/diagnostics/` | Retained raw-temperature and startup diagnostics explaining the numerical choices |

All generated files and caches stay in this step directory. No packages or
application kernels were changed. The reference CSVs and reconstruction JSON
are retained as inputs; a normal run does not need to repeat PDF extraction.
