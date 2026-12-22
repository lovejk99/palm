# U–Zr Constituent Redistribution: Simulation and Reproduction Plan

## 1. Purpose and reading guide

This plan follows Zr redistribution from isothermal diffusion couples to radial fuel calculations for DP-81 and DP-11. It examines how chemical and thermal fluxes form the radial profile, how porosity and sodium alter that profile through heat flow, and how excess vacancies affect chemical transport under otherwise identical conditions.

### 1.1 Papers and progression

- **Part 1** establishes the material functions and radial model. Hirschhorn (2020) supplies the isothermal two-phase couple and Hirschhorn (2019) the radial fuel model. Quaini (2018), Li (2010), Kim (2014), Galloway (2015) and Mohanty (2011) supply supporting inputs. See the [Part 1 report](../problem/uzr/p1_hirschhorn/ReadMe.md) for existing results and the outstanding three-panel Li comparison.
- **[Part 2](#4-part-2-porosity-and-sodium-infiltration)** uses Jung (2025) to test the heat balance, then the conductivity correlation, porosity and sodium infiltration. The published figures, calculations with selected effects disabled, and the PALM implementation of Jung’s Baseline serve different purposes.
- **[Part 3](#5-part-3-irradiation-enhanced-chemical-diffusion)** tests the vacancy law of Wen (2022). A DP-81 pair uses Wen’s prescribed temperature and short duration. A separate pair for each pin uses the Part 2 heat model. The latter tests whether the law can replace selected fitted factors on the common model.

Parts 2 and 3 describe planned work. The numerical examples in Sections 4 and 5 are checks derived from source equations or figure coordinates. Completed simulations, detailed methods, plots and numerical diagnostics belong in the step reports. Start every independent case with fresh fuel. Earlier results supply comparisons and reusable model definitions.

Figure, table and equation numbers refer to the named publication in [References and files](#7-references-and-files). Section and step numbers refer to this document unless a paper is named.

### 1.2 Step sequence

| Step | Model change | Source or comparison |
| --- | --- | --- |
| 1.1 | Free-energy materials | Quaini (2018), SGTE/PURE5 coefficients |
| 1.2 | Gamma tracer diffusion and mobility | Li (2010), Table 2 and complete Fig. 2 |
| 1.3 | Isothermal gamma diffusion couple | Li (2010), Fig. 5b |
| 1.4 | Isothermal beta/gamma KKS couple | Hirschhorn (2020), Figs. 2, 7 and Table 1 |
| 1.5 | Simplified radial KKS, prescribed temperature | Hirschhorn (2019), Fig. 3 |
| 1.6 | Thermal migration | Hirschhorn (2019), Fig. 3 |
| 1.7 | Coupled heat conduction | Hirschhorn (2019), Fig. 3 and optimized cases in Fig. 6 for context |
| 1.8 | Published optimized modifiers, DP-81 | Hirschhorn (2019), Figs. 4, 6, 7 and Table 2 |
| 1.9 | DP-11 and numerical sensitivity study | Hirschhorn (2019), Fig. 5 |
| 2.1 | DP-81 heat balance with prescribed conductivity | Jung, Fig. 5c as input and Fig. 5b as comparison |
| 2.2 | Dense alloy with no sodium | Jung, Eqs. (27)–(30), Fig. 3a and the zero-porosity series in Fig. 5 |
| 2.3 | Constant and phase-dependent porosity without sodium | Jung, Eq. (33) and Fig. 5a–d |
| 2.4 | Sodium series and the DP-81 Baseline | Jung, Figs. 3b, 5a–d and 6a–d |
| 2.5 | DP-11 with the same constitutive choices | Jung, Fig. 4 |
| 3.1 | DP-81 with and without the vacancy term | Wen, Figs. 2–3 under prescribed temperature, then Step 2.4 under coupled heat flow |
| 3.2 | Transfer of the vacancy law to DP-11 | Step 2.5 and Jung, Fig. 4 |

### 1.3 Common reporting and workflow

Identify published inputs, derived values and project assumptions separately. Preserve the original units and statements when resolving ambiguities. Report discrepancies directly. Differences from a publication must never cause an unsuccessful program exit. Keep errors for malformed inputs, missing required outputs, solver failures and failed implementation tests.

Extract references independently of calculated profiles. Compare predicted curves and post-irradiation examination (PIE) symbols separately, recording visible domains, uncertainty and exclusions. Give numerical results with units, figures, differences and limitations. Document mass conservation, field ranges, weak KKS residuals, heat balance, time completion and refinement as applicable to the equations solved. See [Directory layout](#25-directory-layout), [Reference-data preparation](#6-reference-data-preparation) and [project guidance](../AGENTS.md).

## 2. Common framework

### 2.1 Governing equations and sign convention

The conserved variable $c$ is the Zr atom fraction. The radial two-phase model uses a gamma field $\phi$, Kim–Kim–Suzuki (KKS) phase compositions and the diffusion potential $w$ in J/m³. With constant molar volume the corresponding molar potential difference is $V_m w$. The flux below transports atom fraction and has units of m/s.

$$

\begin{aligned}
\frac{\partial c}{\partial t}&=-\nabla\cdot\mathbf J,
&\mathbf J&=-M_c\,\nabla w+M_T\,\frac{\nabla T}{T},\\
w&=\frac{\delta F}{\delta c},
&\frac{\partial\phi}{\partial t}&=-L\,\frac{\delta F}{\delta\phi},\\
0&=\nabla\cdot(k\,\nabla T)+\dot q .
\end{aligned}

$$

Use only the active equations. The couples are isothermal. Steps 1.5–1.6 and the short DP-81 pair in Step 3.1 prescribe temperature. Steps 1.7–1.9, 2.2–2.5 and the coupled Part 3 cases solve the quasi-steady heat balance at each time. Step 2.1 solves heat alone. Quasi-steady conduction assumes thermal relaxation is fast compared with redistribution and removes the need for transient heat capacity data.

A positive $M_T$ gives a thermal contribution toward increasing temperature. The direction of the **total** flux also depends on $\nabla w$. In a closed fuel domain impose $\mathbf n\cdot\mathbf J=0$ on the sum of the two terms. A vanishing composition gradient alone does not enforce this condition under a temperature gradient.

| Source | Printed form | PALM treatment |
| --- | --- | --- |
| Mohanty (2011), Eqs. (1)–(3) | The thermal term uses a difference of species mobility–heat products | Use that difference for gamma with the Part 1 molar heats and mobilities. |
| Hirschhorn (2019), Eq. (1) and Jung (2025), Eq. (1) | Both subtract the thermal term inside the divergence | Keep the balance as printed. The negative alpha and beta coefficients and gamma subtraction are separate [constitutive interpretations](#33-part-1-source-interpretations). |
| Wen (2022), Eqs. (1)–(4), (24) | The same flux signs with enhanced chemical mobility | Replace $M_c$ in the chemical term as specified in [Section 5.1](#51-wen-enhancement-formula). |

### 2.2 MOOSE objects

The split formulation tests the mass balance with variable `w` and the diffusion-potential definition with `c`. The table describes the existing inputs and the proposed reuse of their kernels.

| Term | Step 1.3 | Two-phase transport |
| --- | --- | --- |
| $\partial c/\partial t$ | `ADCoupledTimeDerivative` (`variable = w`, `v = c`) | Same |
| Chemical flux | `ADSplitCHWRes` | Same, with the case-specific mobility |
| Thermal flux | Absent | `ADThermalMigration` where enabled |
| Definition of $w$ | `ADSplitCHParsed` with $\kappa_c=0$ | `KKSSplitCHCRes`, `KKSPhaseConcentration`, `KKSPhaseChemicalPotential` |
| Phase evolution | Absent | `TimeDerivative`, `KKSACBulkF`, `KKSACBulkC`, `ACInterface` |
| Temperature | Constant | Prescribed field or `ADHeatConduction`, `ADMatHeatSource` and surface `DirichletBC` |

Step 1.3 uses `ADDerivativeParsedMaterial` for the original gamma energy. The KKS inputs use `DerivativeParsedMaterial` for each phase energy, `SwitchingFunctionMaterial` for $h$, `BarrierFunctionMaterial` for $g$ and `GenericConstantMaterial` for $L$ and $\kappa$. Couple a solved temperature to both phase energies and to the appropriate KKS kernel arguments. See [Step 1.9 input](../problem/uzr/p1_hirschhorn/step1_9_dp11/step1_9.i).

Use automatic differentiation (AD) for the state-dependent transport and heat coefficients. Include all current dependencies, especially $\phi$ in the porosity and $T$ in the vacancy factor. Only prescribed time functions such as burnup may be updated independently via `FunctionAux`. Use a monolithic `NEWTON` solve with LU/MUMPS for the constrained systems and `IterationAdaptiveDT` for the transients. Pivoting accommodates zero diagonal blocks in the KKS constraints.

### 2.3 Why `ADThermalMigration` replaces `SoretDiffusion`

The [PALM kernel](../src/kernels/ADThermalMigration.C) reads the signed AD property `thermal_mobility` directly. For test function $\psi$ its contribution is

$$

R_{\mathrm{TM}}=-\int_\Omega \frac{M_T}{T}\,\nabla T\cdot\nabla\psi\,\mathrm dV .

$$

MOOSE’s `SoretDiffusion` uses the coefficient $D\,Q\,c/(k_B T^2)$ with $k_B$ in eV/K. Equivalence requires $D\,Q\,c=-k_B T M_T$. In the energy-density convention of this plan, one possible decomposition for $c>0$ and $M_c>0$ is

$$

D=\frac{RT M_c}{V_m c},\qquad
Q_{\mathrm{mol}}=-\frac{V_m M_T}{M_c},\qquad
Q=\frac{k_B}{R}\,Q_{\mathrm{mol}} .

$$

Here $Q_{\mathrm{mol}}$ is in J/mol and the kernel takes $Q$ in eV. Use the same numerical $k_B$ as the kernel for an exact algebraic comparison. The [equivalence test](../test/tests/kernels/ad_thermal_migration/soret_equivalence.i) instead defines its energy per atom in eV. Its mobility normalization differs accordingly.

Factoring the coefficient introduces divisions that may be undefined at pure endpoints even when the combined flux has a finite limit. Also, `SoretDiffusion` differentiates its explicit concentration and temperature terms while holding the two material properties fixed. `ADThermalMigration` includes the derivatives of the supplied AD mobility. MOOSE’s `ADCHSoretMobility` uses the opposite residual sign for the same supplied coefficient. The [PALM tests](../test/tests/kernels/ad_thermal_migration/) cover a steady solution, reversed gradient, Jacobian and kernel equivalence.

### 2.4 Units and conversions

| Quantity | Unit in PALM | Conversion or convention |
| --- | --- | --- |
| Length, time, temperature | m, s, K | Add 273.15 to a temperature in °C |
| Molar energies and heats of transport | J/mol | Divide the molar free energy by $V_m$ once to obtain J/m³ |
| Molar volume in the fuel model | m³/mol | $1.249\times10^{-5}$ |
| Molar volume in Step 1.4 | m³/mol | $1.309\times10^{-5}$ |
| Atomic mobility $\beta_i$ | m² mol/(J s) | $D_i^*=RT\beta_i$ |
| $M_c$ | m⁵/(J s) | Multiplies the gradient of a potential in J/m³ |
| $M_T$ | m²/s | Signed coefficient in Section 2.1 |
| $L$ | m³/(J s) | Phase mobility |
| Conductivity | W/(m·K) | Multiply Jung’s plotted W/(mm·K) values by 1000 |
| Linear power and volumetric heating | W/m and W/m³ | Divide uniform power per length by the cross-sectional area |
| Burnup $B$ | Fraction | 3.6 at.% is 0.036 |
| Mohanty’s per-atom heats | J/mol after conversion | Multiply by Avogadro’s constant. Retain +15.06 kJ/mol for U and −105.4 kJ/mol for Zr. |
| Vacancy formation energy | eV | Use $k_B$ in eV/K for the vacancy exponential only |

### 2.5 Directory layout

```text
palm/problem/uzr/
├── p0_mohanty/
│   ├── SD_Fitted/
│   ├── SD_non_Fitted/
│   └── ADTM_non_Fitted/
├── p1_hirschhorn/
│   ├── step1_1_thermo/          simplified and original free-energy materials
│   ├── step1_2_gamma_kinetics/  γ tracer diffusivities and chemical mobility
│   ├── step1_3_gamma_couple/
│   ├── step1_4_beta_gamma_couple/
│   ├── step1_5_kks_prescribed_T/
│   ├── step1_6_thermotransport/
│   ├── step1_7_heat/
│   ├── step1_8_dp81/
│   ├── step1_9_dp11/
│   └── ReadMe.md                Part 1 reports and script usage
├── p2_jung/
│   ├── step2_1_heat/
│   ├── step2_2_k0/
│   ├── step2_3_porosity/
│   ├── step2_4_sodium/
│   ├── step2_5_dp11/
│   └── README.md
└── p3_wen/
    ├── step3_1_red_dp81/
    ├── step3_2_red_dp11/
    └── README.md
```

Use the following layout for new work. The script names illustrate the division of responsibilities.

```text
step_directory/
├── ReadMe.md                 ends with the complete script reference
├── step_input.i              MOOSE input
├── scripts/
│   ├── digitize.py           source extraction and provenance
│   ├── thermodynamics.py     shared numerical preparation
│   ├── run.py                preparation and solver execution
│   ├── analyze.py            numerical tables and diagnostics
│   └── plot.py               figures from saved tables/reference data
├── tests/                    tests, when needed
├── reference/                source artwork, extracted data and methods
└── results/                  generated inputs, raw outputs, tables and figures
```

Keep every executable helper in `scripts/` or `tests/`. Resolve input and output paths from the script’s location. Store generated files, logs and caches inside the owning step. Preparation may run before the solver in `scripts/run.py`. Keep extraction, analysis and plotting independently runnable. A separate orchestration program may explicitly call each stage.

End every affected `ReadMe.md` with the purpose, inputs, outputs, side effects and exact step-directory invocation of every maintained script, module and test. Include library imports and callers, environments, workflow order, optional flags and how to regenerate plots from saved data. See [AGENTS.md](../AGENTS.md).

The Part 2 and Part 3 directories exist as placeholders. The central `data/` and `scripts/` directories are reserved. The planned work reuses `ADThermalMigration` and existing MOOSE objects. The current step files and archives remain unchanged.

---

## 3. Part 1: Hirschhorn radial fuel model and diffusion-couple preparation

Use the following formula reference and step plans. Numerical reports remain in each step’s ReadMe.

### 3.1 Part 1 model formulas

The next two equations give the simplified molar free energies (J/mol) used in the radial fuel model from Step 1.5. In its gamma energy, only the mixing terms use 1010 K. The pure-element Gibbs energies use the physical temperature. Step 1.4 uses the original diffusion-couple energies listed in its own parameter table. [Hirschhorn et al. (2019), Eqs. 18–19](paper_Hirschhorn_2019#page=4) · [Part 1 source interpretations](#33-part-1-source-interpretations)

$$

f_{\mathrm m,\alpha\beta}=(1-c)\,G^{\alpha\text{-U}}+c\left(38000+G^{\alpha\text{-Zr}}\right)+RT\left[(1-c)\ln(1-c)+c\ln c\right]-7000\,c(1-c)+24.0\,T-23500.0

$$

$$

f_{\mathrm m,\gamma}=(1-c)\,G^{\gamma\text{-U}}+c\,G^{\beta\text{-Zr}}+RT_{\mathrm{ref}}\left[(1-c)\ln(1-c)+c\ln c\right]+c(1-c)\left[28369.0639-14.741714\,T_{\mathrm{ref}}+4992.02639(1-2c)+2609.10711(1-2c)^2\right],
\qquad T_{\mathrm{ref}}=1010\ \mathrm K

$$

In the code and the remaining step descriptions, $f_i=f_{\mathrm m,i}/V_m$ denotes energy density in J/m³. With the same constant $V_m$ in both phases, $w=\partial f_i/\partial c_i=(\mu_{\mathrm{Zr}}-\mu_U)/V_m$; $w$ is not a molar chemical potential.

Phase field (Hirschhorn (2019), Eqs. 2–12): $h=\phi^3(6\phi^2-15\phi+10)$, $g=\phi^2(1-\phi)^2$, $F=\int\{(1-h)f_{\alpha\beta}(c_{\alpha\beta},T)+hf_\gamma(c_\gamma,T)+Wg+\tfrac{\kappa}{2}\lvert\nabla\phi\rvert^2\}\,\mathrm dV$, $\kappa=3l\sigma$, $W=6\sigma/l$ with $l=500$ µm and $\sigma=0.5$ J/m², $L=2.5\times10^{-10}$ m³/(J s). Thus $\kappa=7.5\times10^{-4}\,\mathrm{J/m}$ and $W=6000\,\mathrm{J/m^3}$. Uppercase $W$ distinguishes the barrier coefficient from solver variable `w`. The KKS constraints are $c=(1-h)c_{\alpha\beta}+hc_\gamma$ and $f'_{\alpha\beta}=f'_\gamma=w$. The α/β switch puts β above 662 °C:

$$

h_{\alpha\beta}(T)=\frac12\left[1+\tanh\frac{T-935.15}{2}\right],
\qquad
\eta_\gamma=\phi,\quad\eta_\beta=h_{\alpha\beta}(1-\phi),\quad\eta_\alpha=(1-h_{\alpha\beta})(1-\phi).

$$

Mobilities (Hirschhorn (2019), Eqs. 13–17 in PALM's sign convention). The modifiers $s$ are 1 until Step 1.8. The chemical factor 1/5 applies from Step 1.5; the following thermal expressions are implemented in Step 1.6 and are absent from the Step 1.5 PDE:

$$

M_c=\frac15\left[(1-h_{\alpha\beta})(1-h)M_c^{\alpha}+h_{\alpha\beta}(1-h)M_c^{\beta}+h\,M_c^{\gamma}\right],
\qquad
M_T=(1-h_{\alpha\beta})(1-h)M_T^{\alpha}+h_{\alpha\beta}(1-h)M_T^{\beta}+h\,M_T^{\gamma}

$$

$$

M_c^{i}=\frac{c_{\alpha\beta}V_m}{RT}\,s_{D,i}\widetilde D_0^{i}e^{-Q_i/RT},
\qquad
M_T^{i}=-\,s_{Q,i}\widetilde Q_i^{*}\,\frac{c_{\alpha\beta}}{RT}\,s_{D,i}\widetilde D_0^{i}e^{-Q_i/RT}
\qquad(i=\alpha,\beta)

$$

$$

M_c^{\gamma}=V_m\,c_\gamma(1-c_\gamma)\left[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}\right],
\qquad
M_T^{\gamma}=s_{Q,\gamma}\,c_\gamma(1-c_\gamma)\left[\beta_U\widetilde Q_U^{*}-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^{*}\right],
\qquad
\beta_i=\frac{s_\gamma}{RT}\exp\left(\frac{Q_i(c_\gamma,T)}{RT}\right)

$$

$Q_i$ follows Li (2010), Eq. (2) and Table 2 for the U–Zr binary:

$$

Q_i=(1-c)\,Q_i^{U}+c\,Q_i^{\mathrm{Zr}}+c(1-c)\sum_{r=0}^{3}{}^{r}Q_i^{U,\mathrm{Zr}}(1-2c)^r .

$$

| Li (2010), Table 2 coefficients (J/mol) | U | Zr |
| --- | --- | --- |
| $Q_i^{U}$ | $-107943.2-135.2T$ | $-68383.1-206.3T$ |
| $Q_i^{\mathrm{Zr}}$ | $RT\ln[3.6\times10^{-5}e^{-242400/RT}+5.3\times10^{-10}e^{-82300/RT}]$ | $RT\ln[3.2\times10^{-7}e^{-167746/RT}+1.14\times10^{-10}e^{-73741/RT}]$ |
| ${}^{0}Q_i^{U,\mathrm{Zr}}$ | $-23537.87-54.27T$ | $-277639.59+166T$ |
| ${}^{1}Q_i^{U,\mathrm{Zr}}$ | $312070.48-176.99T$ | $-81672.40+23.04T$ |
| ${}^{2}Q_i^{U,\mathrm{Zr}}$ | $-252306.31+187.94T$ | $-42148.42+36.49T$ |
| ${}^{3}Q_i^{U,\mathrm{Zr}}$ | $6979.57$ | $735973.01$ |

Heat conduction (from Step 1.7; Kim (2014), Eqs. 1, 2, 13, 14; Galloway (2015), Fig. 12):

$$

k=k_c(B)\,k_{\mathrm{U\text{-}Zr}}(T,x),
\qquad
k_{\mathrm{U\text{-}Zr}}=\left(1-\sqrt{1-x}\right)k_{\mathrm{Zr}}+\sqrt{1-x}\left[(1-x)k_U+x\,k_{c,\mathrm{Zr}}\right],
\qquad
x=W_{\mathrm{Zr}}=\frac{c\,M_{\mathrm{Zr}}}{c\,M_{\mathrm{Zr}}+(1-c)M_U}

$$

$$

k_U=21.73+1.591\times10^{-2}T+5.907\times10^{-6}T^2,
\qquad
k_{\mathrm{Zr}}=8.853+7.082\times10^{-3}T+2.533\times10^{-6}T^2+2992/T

$$

$$

k_{c,\mathrm{Zr}}=-102.0+200.1x-109.2x^2+9.435\times10^{-3}T+3.459\times10^{-5}T^2-0.02093\,xT

$$

$$

\dot q=\frac{q'(1-B)}{\pi r_0^2}\left(1.248345-1.128840\,c\right),
\qquad
B=B_{\mathrm{end}}\frac{t}{t_{\mathrm{end}}}

$$

$k_c(B)$ is piecewise linear: 1 at $B=0$, 0.50 at $B=0.0075$, 0.70 at $B=0.015$, then constant. Retain the printed source coefficients. When checking integrated power, account for their rounding separately from numerical conservation.

Step 1.7 solves the quasi-steady heat balance $0=\nabla\cdot(k\,\nabla T)+\dot q$ at each redistribution time step. No density or heat-capacity coefficient is fitted. Temperature is a nonlinear unknown and must be coupled into the chemical-potential and phase-equation Jacobians as well as the AD heat/transport kernels. The initial heat profile is the beginning-of-life uniform-composition Kirchhoff solution; Fig. 3 temperature data are used only for comparison.

### 3.2 Parameter-table conventions

The step tables list physical names, symbols, values or formula locations, and sources, including inherited parameters. Model tables separately identify geometry, duration, initial/boundary conditions and discretization.

The formulas above are a shared reference, not an additional model variation. Gamma atomic mobilities use the local KKS gamma concentration. A molar free energy is converted to energy density once using the step’s molar volume. The original Quaini beta/gamma model in Step 1.4 does not use the later simplified-energy chemical factor.

### 3.3 Part 1 source interpretations

| Input or equation | Source paper and issue | Choice to use and disclose |
| --- | --- | --- |
| Thermal-flux sign | Hirschhorn (2019), Eqs. 1 and 21; thermal-transport conventions also discussed by Galloway (2015) | Use PALM’s stated flux convention, with negative alpha/beta thermal mobilities and the adopted gamma subtraction. Use the negative mobility ratio for comparison with effective heat of transport, explicitly identifying the sign conversion. |
| Gamma thermal mobility | Hirschhorn (2019), Eq. 17 prints a sum; Mohanty (2011), Eq. 3 uses the adopted subtraction form | Retain Mohanty’s subtraction as an interpretation; compare the full effective-heat curve in Step 1.8. |
| Alpha/beta phase switch | Hirschhorn (2019), Eq. 3 has an offset/orientation inconsistent with a zero-to-one beta fraction at higher temperature | Use the zero-to-one increasing switch in [Part 1 model formulas](#31-part-1-model-formulas). |
| Combined alpha/beta energy correction | Hirschhorn (2019), Eq. 18 differs from Wen (2022) and Jung (2025) | Retain $24T-23500$ J/mol, following the latter papers. State that this changes the printed Hirschhorn expression. |
| Gamma mixing energy | Hirschhorn (2019), Eq. 19 has ambiguous concentration factors | Use Quaini (2018)’s bcc end-member weighting and Redlich–Kister powers $(1-2c)^k$. |
| Gamma modifier mapping | Hirschhorn (2019), Table 2 labels gamma chemical and thermal mobilities separately | Main case: shared atomic-mobility scaling. Step 1.8 also calculates the independent chemical-only scaling interpretation. No new fitting. |
| Linear power units | Hirschhorn (2019) prints 240 W/m for DP-81; Jung (2025) uses 24 kW/m | Adopt 24000 W/m for DP-81 and 25000 W/m for DP-11, retaining the documented unit interpretation. |
| Duration and initialization | Hirschhorn (2019) does not give a complete simulation-time/initial-field prescription | Use the explicit per-step assumptions. The experimental irradiation duration is not automatically a reported simulation duration. |
| Unary coefficients | Quaini (2018) adopts SGTE; Jung (2025)’s appendix has inconsistent terms | Use the retained official PURE5.1 coefficients in this Plan’s Appendix A. |

### 3.4 Steps

#### Step 1.1: Prepare the free energies (no PDE)

Goal: obtain two reusable thermodynamic descriptions. Each description contains the energies of the phases used later, rather than one energy for the entire alloy.

| Description | Required phase energies | Used in |
| --- | --- | --- |
| Simplified Hirschhorn, with this Plan’s [Part 1 source interpretations](#33-part-1-source-interpretations) corrections | $f_{\alpha\beta}(c,T)$ and $f_\gamma(c,T)$ from this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | Steps 1.5 onward |
| Original Quaini | $f_\alpha(c,T)$, $f_\beta(c,T)$ and $f_\gamma(c,T)$ | Steps 1.3–1.4 |

- Prepare: use the unary functions in Appendix A. For original α-U use $G_{\mathrm{Zr}}=G_{\mathrm{HSER}}^{\mathrm{Zr}}+38000$ and ${}^0L=-7000$; for β-U use $G_U=G^{\beta\text{-U}}$, $G_{\mathrm{Zr}}=G_{\mathrm{HSER}}^{\mathrm{Zr}}+3400$ and ${}^0L=27000$. In `original_gamma`, Quaini’s bcc end-members, ideal mixing and temperature-dependent interaction coefficient all use the physical $T$. In `simplified_gamma`, the gamma mixing terms use $T_{\mathrm{ref}}=1010\,\mathrm{K}$ and the end-members retain $T$. [Quaini et al. (2018), Appendix D, BCC_A2](paper_Quaini_2018#page=20) · [Hirschhorn et al. (2019), Eq. 19](paper_Hirschhorn_2019#page=4)
- Implement: `DerivativeParsedMaterial` expressions with composition derivatives through second order. Convert molar energies to energy density with $f=f_{\mathrm m}/V_m$. Keep all generated files in `step1_1_thermo/`.
- Minimal check: compare $f$, $\partial f/\partial c$ and $\partial^2f/\partial c^2$ against direct evaluation at just three representative points: $(c,T)=(0.02,900\,\mathrm{K})$, $(0.22,950\,\mathrm{K})$ and $(0.67,1023.15\,\mathrm{K})$. Use one element, `MaterialRealAux`, no PDE; agreement tolerance `rtol = 1e-10`, `atol = 1e-3 J/m³` after unit conversion.
- Source and branch verification: `run.py --verify-unaries` expands the three points to 15, adding 298.15, 1223 and 2127.999 K and the three uranium breakpoints (941.5, 955, 1049 K), each with ±0.001 K neighbors at $c=0.22$. It checks 56 source evaluations, 75 actual MOOSE unary values and 225 phase energies/derivatives. All pass; maximum phase absolute error is $9.54\times10^{-6}\,\mathrm{J/m^3}$. The pure-element audit reads the archived PURE5 files directly.
- Done when: both descriptions are available as checked material expressions, with units, sources and the run command recorded in `ReadMe.md`. Full phase-diagram reconstruction, figure digitization and temperature-dependent initialization tables are optional supporting work. The modified β parameter and tie-line check belong to Step 1.4; equilibrium initialization belongs to Step 1.5.

#### Step 1.2: Prepare γ tracer diffusivities and chemical mobility (no PDE)

Purpose: obtain the two species diffusion functions required by the cited Li assessment, then convert them to the mobility consumed by the phase-field equation. A single constant diffusion coefficient would discard the composition and temperature dependence used by Hirschhorn.

- Original source: Li (2010) Eq. (2), Table 2, reproduced in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) and the step's `ReadMe.md`. Li is Hirschhorn's cited γ-mobility source. The signed quantity $Q_i$ already includes the Arrhenius prefactor and activation term; use $D_i^*=\exp(Q_i/RT)$ and $\beta_i=D_i^*/(RT)$, with no extra negative sign.
- Output needed for isothermal diffusion: the two tracer diffusivities and $M_c^\gamma=V_m c(1-c)[c\beta_U+(1-c)\beta_{\mathrm{Zr}}]$. The tabulated kinetic average $D_{\mathrm{kinetic}}=cD_U^*+(1-c)D_{\mathrm{Zr}}^*$ is not generally the interdiffusion coefficient. With the chosen free energy, $\widetilde D=M_c^\gamma f_\gamma''=D_{\mathrm{kinetic}}c(1-c)f_{\mathrm m,\gamma}''/(RT)$.
- Existing checks at the five states $(c,T)=(0.22,1100)$, $(0.44,974)$, $(0,1100)$, $(1,1100)$ and $(0.13,1223)$ cover the six MOOSE–Python material properties. Keep these implementation regressions. The independent Fig. 2a,c readings at 1100 K are $D_U^*=6.489665\times10^{-13}\,\mathrm{m^2/s}$ and $D_{\mathrm{Zr}}^*=9.486492\times10^{-15}\,\mathrm{m^2/s}$. The full three-panel comparison remains outstanding.

**Required source figure.** Reproduce the complete [Li (2010) Fig. 2](paper_Li_2010#page=3), journal p. 222 / PDF p. 3. It has three panels. Their mapping to the functions in the code is:

| Panel | Published quantity | Function and composition | Published horizontal axis | Temperature corresponding to axis limits |
| --- | --- | --- | --- | --- |
| 2a | U self-diffusion in bcc U | $D_U^*(c=0,T)$ | $10000/T=6.5\text{–}10$ | 1000–1538.46 K |
| 2b | Zr self-diffusion in bcc Zr | $D_{\mathrm{Zr}}^*(c=1,T)$ | $10000/T=4\text{–}10$ | 1000–2500 K |
| 2c | Zr tracer diffusion in bcc U | $D_{\mathrm{Zr}}^*(c=0,T)$ | $10000/T=6.5\text{–}10$ | 1000–1538.46 K |

The limits above describe the figure axes, not experimental validity or phase-stability intervals. Extract the actual endpoints of each black curve and evaluate numerical source comparisons only where that curve is visible. Any calculated extension to the plot limits must be identified. In particular, the low- and high-temperature portions of a bcc end-member curve can be metastable extrapolations. Fig. 2 does not contain a separate U-in-bcc-Zr panel; do not invent a published reference for that fourth end-member function.

1. **Extract the reference independently.** Extend `digitize.py` to extract all three black assessed curves from the PDF artwork without importing the mobility evaluator. Preserve panel-specific axis calibration, source coordinates, visible curve domains and reading uncertainty. Also digitize the resolvable experimental symbols separately, keeping their literature series: Adda and Kirianenko [10] and Bochvar et al. [11] in 2a; Lundy et al. [13] and Patil [12] in 2b; Fedorov et al. [14] in 2c. Exclude legend symbols. Record ambiguous or overlapping symbols rather than assigning invented measurements.
2. **Generate the complete figure.** Evaluate the Table 2 functions on at least 200 points per panel, uniformly spaced in the published inverse-temperature coordinate. Plot all three panels with the original axis scales, calculated curves, independently extracted published curves, and experimental symbols with their source labels. Use $\log_{10}[D^*/(\mathrm{m^2/s})]$ vertically and $10000/T$ horizontally, with $T$ in kelvin. The curvature in 2b must follow the two-exponential expression directly; do not replace it by a fitted straight Arrhenius line. Include sparse MOOSE evaluation markers to connect the plotted Python curves to the actual material implementation.
3. **Check multiple temperatures numerically.** Require the checkpoints 1000, 1100, 1200, 1300, 1400 and 1500 K for panels 2a,c and the same temperatures plus 1750, 2000, 2250 and 2500 K for panel 2b. A checkpoint outside a visible source curve is an equation/MOOSE check only and must not receive an invented paper value. In addition, compare calculated and extracted black curves at no fewer than 25 uniformly spaced inverse-temperature coordinates over each visible curve domain, including its endpoints. This samples both the slope in 2a,c and the curvature in 2b. Preserve the five existing mixed-state/endpoint checks and extend the one-element MOOSE evaluation to both pure-host compositions at the new checkpoint temperatures. Keep `rtol = 1e-10`, `atol = 0` for all six material properties; $M_c^\gamma=0$ at either pure endpoint while tracer diffusivities remain positive and finite. High-temperature tracer checks do not call the Step 1.1 free-energy functions or extend their documented unary validity range.
4. **Report curve and experimental comparisons separately.** Use the error in decades defined below. Report maximum absolute and RMS errors for each panel with domain coverage and exclusions. Estimate extraction uncertainty for each panel independently. The earlier 0.02-decade estimate applies only to the two original readings. Report experimental residuals and counts by literature series separately. Li fitted the assessment to those measurements, so the comparison cannot establish independent experimental validation. Graphical reading uncertainty describes extraction precision.

$$

\Delta_j=\log_{10}\!\left[\frac{D_{\mathrm{calc}}^*(T_j)}{D_{\mathrm{Li\ curve}}^*(T_j)}\right],\qquad
E_{\max}=\max_j\lvert\Delta_j\rvert,\qquad
E_{\mathrm{RMS}}=\sqrt{\frac{1}{N}\sum_{j=1}^{N}\Delta_j^2}.

$$

**Required outputs and completion.** Store the extracted curves in `reference/li_fig2_curves.csv`, the experimental readings in `reference/li_fig2_experiments.csv`, and calibration, uncertainty and exclusions in an accompanying methods file. Save `results/li_fig2_reproduction.png` and `.pdf`, the temperature sweep in `results/diffusion_temperature_sweep.csv`, pointwise errors in `results/li_fig2_curve_comparison.csv`, and per-panel/experimental-series summaries in JSON. Keep extraction in `scripts/digitize.py`, material execution in `scripts/run.py`, analysis in `scripts/analyze.py` and figure generation in a separate `scripts/plot.py`. Report all three panels, their visible curve coverage, source chain, numerical errors and limitations in `ReadMe.md`. These are planned outputs. Retain errors for execution failures, incomplete data and failed material regressions. A difference from Li’s curves is a result to report, never an exit condition.

**Coverage limit.** All Fig. 2 curves are pure-host limits, where $c(1-c)=0$. They verify temperature dependence of the end-member functions but cannot validate the alloy interaction coefficients. Keep the Table 2 transcription checks and the mixed-state material comparisons; alloy interdiffusion is tested in Step 1.3. A separate investigation of Li Fig. 3 must distinguish its thermodynamic model from the Quaini-based implementation and is not silently counted as a tracer-curve check.

**Thermal preview and reuse.** The six-property workflow retains $M_T^\gamma$ from the existing Mohanty-based choice, using rounded molar heats +15060 and −105400 J/mol. These heats are not required for tracer or isothermal chemical diffusivity; the thermal-sign interpretation remains separate. `tracer_diffusivities(c,T)` returns the two species functions, and `evaluate(c,T,vm)` retains the six material properties. Preserve `results/diffusion_coefficients.csv` for direct reuse. Step 1.3 uses the chemical mobility with original γ thermodynamics; Step 1.5 evaluates it at the KKS gamma concentration and uses the stated factor 1/5. The expanded figure verification requires no new PDE or kinetic fit.

#### Step 1.3: Single-phase γ interdiffusion (isothermal couple)

- Adds: the first PDE: split Cahn–Hilliard with `ADSplitCHParsed`, Quaini’s original bcc free energy $f_\gamma(c,T)$ evaluated at the annealing temperature, $M_c^\gamma$ with Li's mobilities, no thermotransport.
- Setup: Li Fig. 5b, Zr against U-13 at.% Zr at 1223 K for 120 h (`end_time = 432000`); 1-D Cartesian, $-1000\le x\le1000$ µm, 1000 elements; $c=0.999$ for $x<0$ and 0.13 for $x>0$ with a 2 µm tanh step.
- Key data: linear interpolation between digitized Muller symbols in Li Fig. 5b gives positions −184.97, −6.91 and +279.83 µm at $x_U=0.1$, $0.5$ and $0.8$, respectively. Reference CSVs and the source artwork are in `step1_3_gamma_couple/reference/`; estimated reading uncertainty is 10 µm and 0.01 atom fraction, not experimental error bars. The 50 % crossing is distinct from the Matano plane, which is defined by mass balance.
- Model comparison: retain Quaini's original γ energy and Li's unmodified mobilities. Li used Chevalier's energy, so this combination is not an exact reproduction of Li's calculation. The computed crossings are −145.13, +7.61 and +219.61 µm; the 10–80 % width is 21.5 % narrower than the experimental width. Its squared width ratio is approximately 0.616, a descriptive diffusivity scale estimate rather than a concentration-dependent diffusivity ratio or a fitted correction.
- Assessment: report absolute crossing errors 39.84, 14.52 and 60.23 µm at U fractions 0.1, 0.5 and 0.8. Using the common experimental width of 464.80 µm gives 8.57%, 3.12% and 12.96%; the middle crossing is the closest match. The simulated width is 364.74 µm, a 100.06 µm (21.53%) shortfall. The former 25%-of-position / 10 µm rules are withdrawn because they lacked a documented scientific acceptance basis. The 10 µm position-reading and 0.01 composition-reading estimates are not experimental error bars or a complete uncertainty for an interpolated crossing. Do not turn them into a new pass/fail threshold. Acceptance must instead be justified using measurement uncertainty and/or an application accuracy requirement with a consistent metric. Until then, record `paper_validation_status = not_established`, `paper_validation_passed = null`, the quantitative errors, and the separate numerical-check status.
- Sanity: $\epsilon_m<10^{-6}$; the Boltzmann–Matano analysis in the step's `analyze.py` returns the input $\widetilde D(c)=M_c^\gamma\,\partial^2 f_\gamma/\partial c^2$ within 10 % over $0.2\le c_\gamma\le0.9$, using the materials from Steps 1.1–1.2. Exclude the nearly flat terminal tails where inversion is ill-conditioned. The completed run has mass error $2.31\times10^{-14}$ and maximum diffusivity error 2.20 %. Refining to 2000 elements and reducing the maximum step from 1800 to 900 s changes the three crossings by at most 0.010 µm, too little to explain the observed position discrepancies. These are implementation checks, not experimental accuracy bounds. The analyzer rejects a different duration. The earlier 648000 s run is retained under `results/archive_180h_before_audit/`; it is not the Fig. 5b validation result.


#### Step 1.4: Two-phase beta/gamma diffusion couple

##### 1. New physical mechanisms or factors

Introduce a moving beta/gamma interface and the Kim–Kim–Suzuki (KKS) phase-concentration constraints. Keep diffusion isothermal; thermal migration and heat conduction enter later.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and domain | 1D Cartesian; −161 to 839 µm; 1000 linear elements | [Hirschhorn (2020)](paper_Hirschhorn_2020); project mesh |
| Annealing temperature, $T$ | 1023.15 K (750 °C) | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Annealing time, $t_{\mathrm{end}}$ | 59400 s (16.5 h) | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Initial interface position, $x_0$ | 339 µm | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Initial composition and phase | Beta-U on the left; gamma U–18.6 at.% Zr on the right; tanh composition and phase profiles | [Hirschhorn (2020)](paper_Hirschhorn_2020), Eq. 14; solve the initial KKS partition |
| Boundaries | Zero solute flux and zero normal phase gradient at both ends | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Time integration | Adaptive BDF2; initial 1 s, maximum 6000 s | Project numerical choice; not a fitted physical parameter |

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Beta and gamma free-energy densities | Use Step 1.1’s `original_beta` and `original_gamma` at 1023.15 K. Apply the beta interaction adjustment below and divide both molar energies by the Step 1.4 molar volume. | [Quaini et al. (2018), Appendix D, BCC_A2](paper_Quaini_2018#page=20) · [Quaini et al., beta-U](paper_Quaini_2018#page=22) · [Hirschhorn et al. (2020), beta adjustment](paper_Hirschhorn_2020#page=5) |
| Original gamma molar free energy (J/mol) | $f_{\mathrm m,\gamma}=(1-c)G^{\gamma\text{-U}}(T)+cG^{\beta\text{-Zr}}(T)+RT[(1-c)\ln(1-c)+c\ln c]+c(1-c)[28369.0639-14.741714\,T+4992.02639(1-2c)+2609.10711(1-2c)^2]$ | Here $c$ is the Zr atom fraction within gamma. [Quaini et al. (2018), Appendix D, BCC_A2](paper_Quaini_2018#page=20) |
| Beta molar free energy, $f_{\mathrm m,\beta}$ | $(1-c_\beta)G^{\beta\mathrm{-U}}+c_\beta(G^{\alpha\mathrm{-Zr}}+3400)+RT[(1-c_\beta)\ln(1-c_\beta)+c_\beta\ln c_\beta]+L_\beta^{(0)}c_\beta(1-c_\beta)$, in J/mol | [Quaini (2018)](paper_Quaini_2018); beta interaction modified by [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Beta interaction energy, $L_\beta^{(0)}$ | 21500 J/mol; retain original 27000 J/mol as a separate thermodynamic comparison | [Hirschhorn (2020)](paper_Hirschhorn_2020) modifies [Quaini (2018)](paper_Quaini_2018) |
| Pure-element Gibbs energies, $G^p(T)$ | Appendix A functions | SGTE / Thermo-Calc PURE5.1; Dinsdale (1991); this Plan’s Appendix A |
| Molar volume, $V_m$ | $1.309\times10^{-5}\,\mathrm{m^3/mol}$ | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal constant |
| Interface width, $l$ | 10 µm | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Interface energy, $\sigma$ | 1 J/m² | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Interface shape constant, $\alpha_{\mathrm{shape}}$ | 2.94 | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Gradient-energy coefficient, $\kappa$; barrier coefficient, $W$ | $\kappa=3l\sigma/\alpha_{\mathrm{shape}}$; $W=6\alpha_{\mathrm{shape}}\sigma/l$ | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Phase-field kinetic coefficient, $L$ | $10^{-9}\,\mathrm{m^3/(J\,s)}$ | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Phase interpolation and barrier functions, $h(\phi)$, $g(\phi)$ | $h=\phi^3(6\phi^2-15\phi+10)$; $g=\phi^2(1-\phi)^2$ | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Fitted beta chemical mobility, $M_\beta$ | $c_\beta(1-c_\beta)(8\times10^{-19}c_\beta^2+10^{-23})\,\mathrm{m^5/(J\,s)}$ | [Hirschhorn (2020)](paper_Hirschhorn_2020), Eq. 15 |
| Fitted gamma chemical mobility, $M_\gamma$ | $c_\gamma(1-c_\gamma)[0.11(0.186-c_\gamma)^{24}+10^{-22}]\,\mathrm{m^5/(J\,s)}$ | [Hirschhorn (2020)](paper_Hirschhorn_2020), Eq. 16 |
| Mixed chemical mobility, $M_c$ | $(1-h)M_\beta+hM_\gamma$; no factor 1/5 in this step | [Hirschhorn (2020)](paper_Hirschhorn_2020) |
| Alternative gamma chemical mobility, $M_\gamma^{\mathrm{Li}}$ | $V_mc_\gamma(1-c_\gamma)[c_\gamma\beta_U+(1-c_\gamma)\beta_{\mathrm{Zr}}]$; Li coefficients in [Part 1 model formulas](#31-part-1-model-formulas) | [Li (2010)](paper_Li_2010); replacement described by [Hirschhorn (2020)](paper_Hirschhorn_2020), Eq. 25 |

##### 4. Paper data to reproduce

[Hirschhorn (2020)](paper_Hirschhorn_2020): reproduce both composition curves in **Fig. 7** (published fitted mobilities and the “DICTRA gamma” replacement). Use **Table 1** for interface position, maximum interdiffusion flux and phase-specific effective diffusivities; use **Fig. 2** for the thermodynamic coexistence interpretation.

##### 5. Other points requiring attention

Run the two published mobility cases independently, with no additional fit. Apply Boltzmann–Matano analysis using Hirschhorn (2020), Eqs. 17–23; exclude the diffuse-interface interval $0.01\le\phi\le0.99$ when evaluating bulk-phase effective diffusivities. This exclusion defines the analysis region, not an agreement criterion.

Represent the pure-U endpoint by $c=10^{-8}$ to keep logarithms finite. Use Newton/MUMPS for the constrained KKS system. Report weak residuals separately from nodal interpolation discrepancies. The fitted mobility case is a reproduction of a calibrated model, not an independent experimental prediction.

#### Step 1.5: Simplified radial KKS model with prescribed temperature

##### 1. New physical mechanisms or factors

Change from the planar diffusion couple to a radial fuel model. Replace the original phase energies by the simplified combined alpha/beta and gamma energies. Use one gamma order parameter; a temperature switch subdivides the non-gamma field into alpha and beta. Prescribe spatially varying temperature, without a thermal-migration flux or heat equation.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.22 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Hirschhorn (2019)](paper_Hirschhorn_2019); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter |
| Prescribed temperature, $T(r)$ | Fixed even-quartic source reconstruction; expression and coefficients below | [Hirschhorn (2019)](paper_Hirschhorn_2019), Fig. 3; project reconstruction |
| Initial phase state | Local common tangent, lever-rule weight, inverse phase interpolation; then solve local KKS partition | Project assumption; the paper does not specify this choice |

Use the same source-derived temperature in the main run and its controls:

$$

T(r)=T_s+a_T[1-(r/r_0)^2]+b_T[1-(r/r_0)^4].

$$

Fit only temperature pixels, enforce center symmetry and the surface value, and retain the coordinates and fit coefficients.

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Combined alpha/beta and gamma free-energy densities, $f_{\alpha\beta}$, $f_\gamma$ | Simplified molar expressions in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); divide by $V_m$ to obtain J/m³ | [Hirschhorn (2019)](paper_Hirschhorn_2019); [Quaini (2018)](paper_Quaini_2018); choices in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Pure-element Gibbs energies, $G^p(T)$ | Temperature-dependent functions in Appendix A | SGTE / Thermo-Calc PURE5.1; Dinsdale (1991); this Plan’s Appendix A |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal molar gas constant |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies still use local temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface width, $l$ | 500 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Phase interpolation and barrier functions, $h(\phi)$, $g(\phi)$ | $h=\phi^3(6\phi^2-15\phi+10)$; $g=\phi^2(1-\phi)^2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Alpha/beta switching temperature, $T_{\alpha\beta}$; switching scale, $\Delta T_{\alpha\beta}$ | 935.15 K; 2 K in $h_{\alpha\beta}=[1+\tanh((T-T_{\alpha\beta})/\Delta T_{\alpha\beta})]/2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); switch orientation is the stated project interpretation |
| Alpha and beta diffusivity prefactors, $\widetilde D_0^\alpha$, $\widetilde D_0^\beta$ | $2.0\times10^{-7}$ and $5.7\times10^{-5}\,\mathrm{m^2/s}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Hofman |
| Alpha and beta diffusion activation energies, $Q_\alpha$, $Q_\beta$ | 170000 and 180000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| U and Zr atomic mobilities in gamma, $\beta_U$, $\beta_{\mathrm{Zr}}$ | Composition- and temperature-dependent expressions and coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Li (2010)](paper_Li_2010), Table 2 |
| Chemical-mobility reduction factor, $f_M$ | 5; divide mixed chemical mobility by $f_M$ once | [Hirschhorn (2019)](paper_Hirschhorn_2019) specifies approximately five; exact value 5 is the project choice |
| Beta diffusivity multiplier, $s_{D,\beta}$; gamma atomic-mobility multiplier, $s_\gamma$; beta heat multiplier, $s_{Q,\beta}$; gamma thermal-term multiplier, $s_{Q,\gamma}$ | All 1 | Unoptimized baseline; [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Prescribed surface temperature, $T_s$ | 900.15 K | [Hirschhorn (2019)](paper_Hirschhorn_2019), Fig. 3 |
| Quadratic and quartic temperature coefficients, $a_T$, $b_T$ | 74.82323447291938 K and 4.526984207737838 K for the retained source reconstruction | [Hirschhorn (2019)](paper_Hirschhorn_2019), Fig. 3 pixels; project even-quartic fit, not published material constants |

##### 4. Paper data to reproduce

[Hirschhorn (2019)](paper_Hirschhorn_2019): use the temperature curve in **Fig. 3** as input, and compare the complete phase curves from that figure with the reduced model. Show the Zr profile as a reduced-model diagnostic; Fig. 3 includes physical effects not yet present here.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

Compare the plotted gamma field $\phi$, not the interpolation weight $h(\phi)$. Define the gamma marker consistently as a $\phi=0.75$ crossing and the alpha/beta marker by equal fractions. These are positions to report. Use smooth source-temperature reconstruction because derivatives enter the chemical potential; document the choice instead of directly interpolating pixel-level noise.

#### Step 1.6: Thermal migration in alpha, beta and gamma

##### 1. New physical mechanisms or factors

Add the thermal-migration contribution to solute flux. Retain the prescribed temperature and all unoptimized kinetic multipliers.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.22 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Hirschhorn (2019)](paper_Hirschhorn_2019); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter |
| Prescribed temperature, $T(r)$ | Fixed even-quartic source reconstruction; expression and coefficients below | [Hirschhorn (2019)](paper_Hirschhorn_2019), Fig. 3; project reconstruction |
| Initial phase state | Local common tangent, lever-rule weight, inverse phase interpolation; then solve local KKS partition | Project assumption; the paper does not specify this choice |

Use the same source-derived temperature in the main run and its controls:

$$

T(r)=T_s+a_T[1-(r/r_0)^2]+b_T[1-(r/r_0)^4].

$$

Fit only temperature pixels, enforce center symmetry and the surface value, and retain the coordinates and fit coefficients.

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Combined alpha/beta and gamma free-energy densities, $f_{\alpha\beta}$, $f_\gamma$ | Simplified molar expressions in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); divide by $V_m$ to obtain J/m³ | [Hirschhorn (2019)](paper_Hirschhorn_2019); [Quaini (2018)](paper_Quaini_2018); choices in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Pure-element Gibbs energies, $G^p(T)$ | Temperature-dependent functions in Appendix A | SGTE / Thermo-Calc PURE5.1; Dinsdale (1991); this Plan’s Appendix A |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal molar gas constant |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies still use local temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface width, $l$ | 500 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Phase interpolation and barrier functions, $h(\phi)$, $g(\phi)$ | $h=\phi^3(6\phi^2-15\phi+10)$; $g=\phi^2(1-\phi)^2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Alpha/beta switching temperature, $T_{\alpha\beta}$; switching scale, $\Delta T_{\alpha\beta}$ | 935.15 K; 2 K in $h_{\alpha\beta}=[1+\tanh((T-T_{\alpha\beta})/\Delta T_{\alpha\beta})]/2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); switch orientation is the stated project interpretation |
| Alpha and beta diffusivity prefactors, $\widetilde D_0^\alpha$, $\widetilde D_0^\beta$ | $2.0\times10^{-7}$ and $5.7\times10^{-5}\,\mathrm{m^2/s}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Hofman |
| Alpha and beta diffusion activation energies, $Q_\alpha$, $Q_\beta$ | 170000 and 180000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| U and Zr atomic mobilities in gamma, $\beta_U$, $\beta_{\mathrm{Zr}}$ | Composition- and temperature-dependent expressions and coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Li (2010)](paper_Li_2010), Table 2 |
| Chemical-mobility reduction factor, $f_M$ | 5; divide mixed chemical mobility by $f_M$ once | [Hirschhorn (2019)](paper_Hirschhorn_2019) specifies approximately five; exact value 5 is the project choice |
| Alpha and beta heats of transport, $\widetilde Q_\alpha^*$, $\widetilde Q_\beta^*$ | 200000 and 450000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Kim (2006) and [Galloway (2015)](paper_Galloway_2015) |
| Gamma U and Zr heats of transport, $\widetilde Q_U^*$, $\widetilde Q_{\mathrm{Zr}}^*$ | +15060 and −105400 J/mol; retained rounded molar values | [Mohanty (2011)](paper_Mohanty_2011) |
| Thermal mobility, $M_T$ | Phase-weighted expression in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); no chemical reduction factor | [Hirschhorn (2019)](paper_Hirschhorn_2019); gamma subtraction from [Mohanty (2011)](paper_Mohanty_2011); sign mapping is an explicit project interpretation |
| Beta diffusivity multiplier, $s_{D,\beta}$; gamma atomic-mobility multiplier, $s_\gamma$; beta heat multiplier, $s_{Q,\beta}$; gamma thermal-term multiplier, $s_{Q,\gamma}$ | All 1 | Unoptimized baseline; [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Prescribed surface temperature, $T_s$ | 900.15 K | [Hirschhorn (2019)](paper_Hirschhorn_2019), Fig. 3 |
| Quadratic and quartic temperature coefficients, $a_T$, $b_T$ | 74.82323447291938 K and 4.526984207737838 K for the retained source reconstruction | [Hirschhorn (2019)](paper_Hirschhorn_2019), Fig. 3 pixels; project even-quartic fit, not published material constants |

##### 4. Paper data to reproduce

[Hirschhorn (2019)](paper_Hirschhorn_2019): reproduce the complete Zr and phase profiles in **Fig. 3**, using its temperature curve as input. Separate published prediction curves from experimental symbols. Compare with Step 1.5 to identify the effect of thermal migration.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Use PALM’s flux $J=-M_c\nabla w+M_T\nabla T/T$. The thermal signs and gamma subtraction are interpretations documented in [Part 1 source interpretations](#33-part-1-source-interpretations), not a literal transcription of every printed equation. Natural boundaries impose zero total solute flux.

Run a zero-thermal-mobility control with otherwise identical inputs. Evaluate material values independently and separate chemical, alpha, beta and gamma thermal flux contributions. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 1.7: Coupled heat conduction

##### 1. New physical mechanisms or factors

Solve the nonlinear heat balance together with redistribution. Introduce composition-dependent fresh-fuel conductivity, a burnup-dependent conductivity multiplier, and a composition- and burnup-dependent heat source. Replace the imposed radial temperature by the calculated temperature.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.22 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Hirschhorn (2019)](paper_Hirschhorn_2019); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter |
| Surface temperature, $T_s$ | 900.15 K | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Linear heat rate, $q'$ | 24000 W/m | [Hirschhorn (2019)](paper_Hirschhorn_2019); power-unit interpretation in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Final burnup, $B_{\mathrm{end}}$ | 0.036 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Initial temperature and phase state | Beginning-of-life, uniform-composition heat equilibrium; then local equilibrium phase field and KKS partition | Project assumption; the paper does not specify this choice |

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Combined alpha/beta and gamma free-energy densities, $f_{\alpha\beta}$, $f_\gamma$ | Simplified molar expressions in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); divide by $V_m$ to obtain J/m³ | [Hirschhorn (2019)](paper_Hirschhorn_2019); [Quaini (2018)](paper_Quaini_2018); choices in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Pure-element Gibbs energies, $G^p(T)$ | Temperature-dependent functions in Appendix A | SGTE / Thermo-Calc PURE5.1; Dinsdale (1991); this Plan’s Appendix A |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal molar gas constant |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies still use local temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface width, $l$ | 500 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Phase interpolation and barrier functions, $h(\phi)$, $g(\phi)$ | $h=\phi^3(6\phi^2-15\phi+10)$; $g=\phi^2(1-\phi)^2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Alpha/beta switching temperature, $T_{\alpha\beta}$; switching scale, $\Delta T_{\alpha\beta}$ | 935.15 K; 2 K in $h_{\alpha\beta}=[1+\tanh((T-T_{\alpha\beta})/\Delta T_{\alpha\beta})]/2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); switch orientation is the stated project interpretation |
| Alpha and beta diffusivity prefactors, $\widetilde D_0^\alpha$, $\widetilde D_0^\beta$ | $2.0\times10^{-7}$ and $5.7\times10^{-5}\,\mathrm{m^2/s}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Hofman |
| Alpha and beta diffusion activation energies, $Q_\alpha$, $Q_\beta$ | 170000 and 180000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| U and Zr atomic mobilities in gamma, $\beta_U$, $\beta_{\mathrm{Zr}}$ | Composition- and temperature-dependent expressions and coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Li (2010)](paper_Li_2010), Table 2 |
| Chemical-mobility reduction factor, $f_M$ | 5; divide mixed chemical mobility by $f_M$ once | [Hirschhorn (2019)](paper_Hirschhorn_2019) specifies approximately five; exact value 5 is the project choice |
| Alpha and beta heats of transport, $\widetilde Q_\alpha^*$, $\widetilde Q_\beta^*$ | 200000 and 450000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Kim (2006) and [Galloway (2015)](paper_Galloway_2015) |
| Gamma U and Zr heats of transport, $\widetilde Q_U^*$, $\widetilde Q_{\mathrm{Zr}}^*$ | +15060 and −105400 J/mol; retained rounded molar values | [Mohanty (2011)](paper_Mohanty_2011) |
| Thermal mobility, $M_T$ | Phase-weighted expression in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); no chemical reduction factor | [Hirschhorn (2019)](paper_Hirschhorn_2019); gamma subtraction from [Mohanty (2011)](paper_Mohanty_2011); sign mapping is an explicit project interpretation |
| Beta diffusivity multiplier, $s_{D,\beta}$; gamma atomic-mobility multiplier, $s_\gamma$; beta heat multiplier, $s_{Q,\beta}$; gamma thermal-term multiplier, $s_{Q,\gamma}$ | All 1 | Unoptimized baseline; [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Fresh U–Zr conductivity, $k_{\mathrm{U-Zr}}(T,W_{\mathrm{Zr}})$ | Kim correlation; all coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Kim (2014)](paper_Kim_2014) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; convert atom to mass fraction | Molar-mass constants adopted in Step 1.7; conversion used with [Kim (2014)](paper_Kim_2014) |
| Burnup conductivity multiplier, $k_c(B)$ | 1 at $B=0$; 0.50 at $B=0.0075$; 0.70 at $B=0.015$; linear between knots, then constant | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Volumetric heat source, $\dot q(c,B)$ | $q'(1-B)(1.248345-1.128840c)/(\pi r_0^2)$ | [Galloway (2015)](paper_Galloway_2015); burnup reduction from [Hirschhorn (2019)](paper_Hirschhorn_2019) |

##### 4. Paper data to reproduce

[Hirschhorn (2019)](paper_Hirschhorn_2019): compare complete final Zr, phase and temperature profiles with **Fig. 3**. Also compare all four temperature profiles in **Fig. 6** at 0, 0.75, 1.50 and 3.60 at.% burnup. State that Fig. 6 uses optimized modifiers while this step uses unit modifiers.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Use quasi-steady conduction rather than introducing unspecified density and heat-capacity parameters. Couple temperature into phase free-energy derivatives as well as transport coefficients. Land exactly at conductivity knots and final burnup.

Check the heat implementation against constant-coefficient radial and frozen-composition Kirchhoff solutions. Preserve the printed source coefficients and account for their rounding in integrated-power checks. Fig. 3 temperature is comparison data here, not an imposed interior profile. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 1.8: Published optimized modifiers for DP-81

##### 1. New physical mechanisms or factors

Apply the four kinetic modifiers published for DP-81. Add a separate gamma-modifier interpretation case. Do not fit new values or change the duration.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.22 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Hirschhorn (2019)](paper_Hirschhorn_2019); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter |
| Surface temperature, $T_s$ | 900.15 K | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Linear heat rate, $q'$ | 24000 W/m | [Hirschhorn (2019)](paper_Hirschhorn_2019); power-unit interpretation in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Final burnup, $B_{\mathrm{end}}$ | 0.036 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Initial temperature and phase state | Beginning-of-life, uniform-composition heat equilibrium; then local equilibrium phase field and KKS partition | Project assumption; the paper does not specify this choice |

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Combined alpha/beta and gamma free-energy densities, $f_{\alpha\beta}$, $f_\gamma$ | Simplified molar expressions in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); divide by $V_m$ to obtain J/m³ | [Hirschhorn (2019)](paper_Hirschhorn_2019); [Quaini (2018)](paper_Quaini_2018); choices in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Pure-element Gibbs energies, $G^p(T)$ | Temperature-dependent functions in Appendix A | SGTE / Thermo-Calc PURE5.1; Dinsdale (1991); this Plan’s Appendix A |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal molar gas constant |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies still use local temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface width, $l$ | 500 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Phase interpolation and barrier functions, $h(\phi)$, $g(\phi)$ | $h=\phi^3(6\phi^2-15\phi+10)$; $g=\phi^2(1-\phi)^2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Alpha/beta switching temperature, $T_{\alpha\beta}$; switching scale, $\Delta T_{\alpha\beta}$ | 935.15 K; 2 K in $h_{\alpha\beta}=[1+\tanh((T-T_{\alpha\beta})/\Delta T_{\alpha\beta})]/2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); switch orientation is the stated project interpretation |
| Alpha and beta diffusivity prefactors, $\widetilde D_0^\alpha$, $\widetilde D_0^\beta$ | $2.0\times10^{-7}$ and $5.7\times10^{-5}\,\mathrm{m^2/s}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Hofman |
| Alpha and beta diffusion activation energies, $Q_\alpha$, $Q_\beta$ | 170000 and 180000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| U and Zr atomic mobilities in gamma, $\beta_U$, $\beta_{\mathrm{Zr}}$ | Composition- and temperature-dependent expressions and coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Li (2010)](paper_Li_2010), Table 2 |
| Chemical-mobility reduction factor, $f_M$ | 5; divide mixed chemical mobility by $f_M$ once | [Hirschhorn (2019)](paper_Hirschhorn_2019) specifies approximately five; exact value 5 is the project choice |
| Alpha and beta heats of transport, $\widetilde Q_\alpha^*$, $\widetilde Q_\beta^*$ | 200000 and 450000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Kim (2006) and [Galloway (2015)](paper_Galloway_2015) |
| Gamma U and Zr heats of transport, $\widetilde Q_U^*$, $\widetilde Q_{\mathrm{Zr}}^*$ | +15060 and −105400 J/mol; retained rounded molar values | [Mohanty (2011)](paper_Mohanty_2011) |
| Thermal mobility, $M_T$ | Phase-weighted expression in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); no chemical reduction factor | [Hirschhorn (2019)](paper_Hirschhorn_2019); gamma subtraction from [Mohanty (2011)](paper_Mohanty_2011); sign mapping is an explicit project interpretation |
| Fresh U–Zr conductivity, $k_{\mathrm{U-Zr}}(T,W_{\mathrm{Zr}})$ | Kim correlation; all coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Kim (2014)](paper_Kim_2014) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; convert atom to mass fraction | Molar-mass constants adopted in Step 1.7; conversion used with [Kim (2014)](paper_Kim_2014) |
| Burnup conductivity multiplier, $k_c(B)$ | 1 at $B=0$; 0.50 at $B=0.0075$; 0.70 at $B=0.015$; linear between knots, then constant | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Volumetric heat source, $\dot q(c,B)$ | $q'(1-B)(1.248345-1.128840c)/(\pi r_0^2)$ | [Galloway (2015)](paper_Galloway_2015); burnup reduction from [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722; enters beta chemical and thermal mobilities | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981; shared scaling in the main interpretation | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma chemical-mobility modifier; see [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma thermal-mobility modifier |

##### 4. Paper data to reproduce

[Hirschhorn (2019)](paper_Hirschhorn_2019): reproduce the complete composition, phase and temperature profiles in **Fig. 4**, all four temperature profiles and center-composition evolution in **Fig. 6**, and all four effective-gamma-property panels in **Fig. 7**. Extract resolvable DP-81 PIE symbols separately from the prediction curve in Fig. 4.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Table 2 labels 9.981 as a gamma chemical-mobility modifier. The main interpretation scales both gamma atomic mobilities, hence both gamma chemical and thermal mobilities, by 9.981; the gamma thermal term additionally receives 1.395. Run a second complete case in which 9.981 scales only gamma chemical mobility. Label both interpretations explicitly.

For Fig. 7, use effective gamma diffusivity $RTM_c^\gamma/(V_mc_\gamma)$ and effective heat of transport $-V_mM_T^\gamma/M_c^\gamma$, evaluated with per-phase chemical mobility before division by five. The heat sign is an explicit PALM/source conversion; Hirschhorn (2019), Eq. 21 prints a positive ratio. Save the alternative factor convention too.

Plot both ordinary radial and RZ-weighted averages because the paper does not specify its weight. State domains and normalization of curve-error norms; keep PIE point comparisons separate. Report a flat source minimum as a region when a unique position cannot be resolved. Include unit-modifier controls and material checks. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 1.9: DP-11 and Part 1 closure

##### 1. New physical mechanisms or factors

Change the operating conditions from DP-81 to DP-11. Retain the optimized material model and its sign/modifier interpretations, with no new fit.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.22 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Duration, $t_{\mathrm{end}}$ | 583.146667 EFPD = 50383872 s, scaled from DP-81 by burnup and linear power | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Hirschhorn (2019)](paper_Hirschhorn_2019); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter |
| Surface temperature, $T_s$ | 910.15 K | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Linear heat rate, $q'$ | 25000 W/m | [Hirschhorn (2019)](paper_Hirschhorn_2019); power-unit interpretation in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Final burnup, $B_{\mathrm{end}}$ | 0.077 | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Saved burnup checkpoints | 0, 0.75, 1.50, 3.60 and 7.70 at.%; land exactly at conductivity knots | Project output choice; conductivity knots from [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Initial temperature and phase state | Beginning-of-life, uniform-composition heat equilibrium; then local equilibrium phase field and KKS partition | Project assumption; the paper does not specify this choice |

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Combined alpha/beta and gamma free-energy densities, $f_{\alpha\beta}$, $f_\gamma$ | Simplified molar expressions in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); divide by $V_m$ to obtain J/m³ | [Hirschhorn (2019)](paper_Hirschhorn_2019); [Quaini (2018)](paper_Quaini_2018); choices in [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Pure-element Gibbs energies, $G^p(T)$ | Temperature-dependent functions in Appendix A | SGTE / Thermo-Calc PURE5.1; Dinsdale (1991); this Plan’s Appendix A |
| Gas constant, $R$ | $8.31446261815324\,\mathrm{J/(mol\,K)}$ | Universal molar gas constant |
| Molar volume, $V_m$ | $1.249\times10^{-5}\,\mathrm{m^3/mol}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gamma mixing reference temperature, $T_{\mathrm{ref}}$ | 1010 K; unary energies still use local temperature | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface width, $l$ | 500 µm | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Interface energy, $\sigma$ | 0.5 J/m² | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Gradient-energy coefficient, $\kappa$ | $3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Double-well barrier coefficient, $W$ | $6\sigma/l=6000\,\mathrm{J/m^3}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); derived from interface width and energy |
| Phase-field kinetic coefficient, $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Phase interpolation and barrier functions, $h(\phi)$, $g(\phi)$ | $h=\phi^3(6\phi^2-15\phi+10)$; $g=\phi^2(1-\phi)^2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Alpha/beta switching temperature, $T_{\alpha\beta}$; switching scale, $\Delta T_{\alpha\beta}$ | 935.15 K; 2 K in $h_{\alpha\beta}=[1+\tanh((T-T_{\alpha\beta})/\Delta T_{\alpha\beta})]/2$ | [Hirschhorn (2019)](paper_Hirschhorn_2019); switch orientation is the stated project interpretation |
| Alpha and beta diffusivity prefactors, $\widetilde D_0^\alpha$, $\widetilde D_0^\beta$ | $2.0\times10^{-7}$ and $5.7\times10^{-5}\,\mathrm{m^2/s}$ | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Hofman |
| Alpha and beta diffusion activation energies, $Q_\alpha$, $Q_\beta$ | 170000 and 180000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| U and Zr atomic mobilities in gamma, $\beta_U$, $\beta_{\mathrm{Zr}}$ | Composition- and temperature-dependent expressions and coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Li (2010)](paper_Li_2010), Table 2 |
| Chemical-mobility reduction factor, $f_M$ | 5; divide mixed chemical mobility by $f_M$ once | [Hirschhorn (2019)](paper_Hirschhorn_2019) specifies approximately five; exact value 5 is the project choice |
| Alpha and beta heats of transport, $\widetilde Q_\alpha^*$, $\widetilde Q_\beta^*$ | 200000 and 450000 J/mol | [Hirschhorn (2019)](paper_Hirschhorn_2019), citing Kim (2006) and [Galloway (2015)](paper_Galloway_2015) |
| Gamma U and Zr heats of transport, $\widetilde Q_U^*$, $\widetilde Q_{\mathrm{Zr}}^*$ | +15060 and −105400 J/mol; retained rounded molar values | [Mohanty (2011)](paper_Mohanty_2011) |
| Thermal mobility, $M_T$ | Phase-weighted expression in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas); no chemical reduction factor | [Hirschhorn (2019)](paper_Hirschhorn_2019); gamma subtraction from [Mohanty (2011)](paper_Mohanty_2011); sign mapping is an explicit project interpretation |
| Fresh U–Zr conductivity, $k_{\mathrm{U-Zr}}(T,W_{\mathrm{Zr}})$ | Kim correlation; all coefficients in this Plan’s [Part 1 model formulas](#31-part-1-model-formulas) | [Kim (2014)](paper_Kim_2014) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; convert atom to mass fraction | Molar-mass constants adopted in Step 1.7; conversion used with [Kim (2014)](paper_Kim_2014) |
| Burnup conductivity multiplier, $k_c(B)$ | 1 at $B=0$; 0.50 at $B=0.0075$; 0.70 at $B=0.015$; linear between knots, then constant | [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Volumetric heat source, $\dot q(c,B)$ | $q'(1-B)(1.248345-1.128840c)/(\pi r_0^2)$ | [Galloway (2015)](paper_Galloway_2015); burnup reduction from [Hirschhorn (2019)](paper_Hirschhorn_2019) |
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722; enters beta chemical and thermal mobilities | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981; shared scaling in the main interpretation | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma chemical-mobility modifier; see [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma thermal-mobility modifier |

##### 4. Paper data to reproduce

[Hirschhorn (2019)](paper_Hirschhorn_2019): reproduce the complete DP-11 composition, phase and temperature profiles and PIE symbols in **Fig. 5**. Keep source predictions and experimental data separate.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

The DP-11 duration is obtained from $284(0.077/0.036)(24/25)$ EFPD as an assumption, not a time reported for the paper’s simulation.

Close Part 1 with separate studies of the Step 1.8 DP-81 baseline. For the mesh study, use 500, 1000 and 2000 elements while holding the maximum time step at 100000 s. For the time-cap study, use maximum steps of 100000, 50000 and 25000 s with 1000 elements. Hold the initial step at 10 s and retain the same adaptive controls and burnup synchronization in both studies. The adaptive solver may choose different accepted time sequences when the mesh changes; describe these as separate changes of numerical controls, not an isolated convergence-order measurement.

Read the existing Step 1.8 baseline and paired refinement as comparison data; store all new executions and analyses under Step 1.9. Keep the paired 2000-element, 50000-s-cap, 5-s-start case separate from the independent studies. Present profiles, pairwise differences, conservation, field ranges and completed times without agreement criteria. Put outcomes and the two-pin comparison in [Part 1 ReadMe](../problem/uzr/p1_hirschhorn/ReadMe.md), with detailed methods and script usage in [Step 1.9 ReadMe](../problem/uzr/p1_hirschhorn/step1_9_dp11/ReadMe.md).

Keep Fig. 5 prediction curves and resolved PIE symbols separate. Retain extraction gaps, source-pixel coordinates, crossing brackets and source overlays; do not assign a uniquely resolved location to a flat or obscured minimum.

## 4. Part 2: Porosity and sodium infiltration

[Jung (2025)](paper_Jung_2025) couples redistribution to heat flow. First test whether the published conductivity profiles explain the temperature profiles. Next test whether the printed material equations give those conductivities at the published states. Only then interpret differences in the evolving composition. This order separates heat balance, material properties and redistribution.

### 4.1 Jung conductivity, porosity and sodium formulas

**Heat and composition.** Use $u=r/r_0$, with the center at zero and the fuel surface at one. In [Jung, Eqs. (25)–(36)](paper_Jung_2025#page=5), interpret the area in Eq. (36) as the fixed cross section $\pi r_0^2$. The initial linear heat generation rate $q'_0$ is in W/m. Apply the burnup reduction once. The source is uniform in space and contains no Part 1 composition multiplier.

$$

B(t)=B_{\mathrm{end}}\frac{t}{t_{\mathrm{end}}},\qquad
\dot q(B)=\frac{q'_0(1-B)}{\pi r_0^2},\qquad
W_{\mathrm{Zr}}=\frac{c\,M_{\mathrm{Zr}}}{c\,M_{\mathrm{Zr}}+(1-c)M_U} .

$$

Use the local **total** atom fraction $c$ for conductivity. The phase compositions still enter the kinetic equations. Set $W_{\mathrm{Pu}}=0$. With $M_U=238.02891\,\mathrm{g/mol}$ and $M_{\mathrm{Zr}}=91.224\,\mathrm{g/mol}$, the stated $c=0.23$ gives $W_{\mathrm{Zr}}\simeq0.10272$. Use the mass fraction on a zero-to-one scale. In Jung’s Eq. (35), $W_i/M_i$ is an amount per unit mass. Normalizing these amounts gives $c=(W_{\mathrm{Zr}}/M_{\mathrm{Zr}})/\sum_i(W_i/M_i)$. Solving for $W_{\mathrm{Zr}}$ gives the expression above and resolves the dimensional inconsistency in Eq. (34).

**Dense alloy.** Eq. (27) indexes the coefficients from zero, while Eqs. (28)–(30) index them from one. Assign the terms by their units and increasing powers of the numerical temperature in kelvin. Here $a_1,a_2,a_3$ follow Eqs. (28)–(30).

$$

\begin{aligned}
k_0(T,c)&=a_1+a_2 T+a_3 T^2,\\
a_1&=17.5\,\frac{1-2.23W_{\mathrm{Zr}}}{1+1.61W_{\mathrm{Zr}}},\\
a_2&=1.54\times10^{-2}\,\frac{1+0.061W_{\mathrm{Zr}}}{1+1.61W_{\mathrm{Zr}}},\\
a_3&=9.38\times10^{-6}.
\end{aligned}

$$

The respective units are W/(m·K), W/(m·K²) and W/(m·K³). This correlation replaces the Kim alloy expression and the empirical burnup multiplier $k_c(B)$ together.

**Porosity.** In Eq. (33), $\eta_\gamma=\phi$ and $\eta_\alpha+\eta_\beta=1-\phi$. Use the plotted phase fraction here. The nonlinear interpolation $h(\phi)$ remains in the KKS constraints, energies and mobilities.

$$

P_{\mathrm{sat}}(\phi)=0.40\phi+0.13(1-\phi),\qquad
s_P(B)=\min\left(\frac{B}{0.010},1\right),\qquad
P(B,\phi)=s_P(B)\,P_{\mathrm{sat}}(\phi).

$$

The ramp follows the paragraph after Eq. (33) for $B\ge0$. After 1 at.% burnup the ramp stays at unity. Local porosity can still change as $\phi$ evolves, consistent with the feedback described in [Jung, Section 4.2](paper_Jung_2025#page=8). The reported zone averages of 40%, 15% and 27% motivated the model. They do not prescribe three radial bands. The constant-porosity cases in Step 2.3 override this law.

**Sodium.** Convert the reported infiltration levels to fractions. Let $p$ be the target level, $P_{\mathrm{Na}}$ the instantaneous level and $\theta$ the numerical temperature in degrees Celsius. Only Eq. (32) uses $\theta$.

$$

\begin{aligned}
P_{\mathrm{Na}}(B)&=p\,\min\left(1,\max\left(0,\frac{B-0.010}{0.005}\right)\right),\\
\theta&=T-273.15,\qquad
k_{\mathrm{Na}}=93-0.0581\,\theta+1.173\times10^{-5}\theta^2,\\
\lambda&=\frac{k_{\mathrm{Na}}}{k_0},\qquad
P_c=1-\frac{3P_{\mathrm{Na}}}{1-P}\,\frac{1-\lambda}{1.163+1.837\,\lambda},\\
k&=P_c(1-P)^{1.5} k_0 .
\end{aligned}

$$

Use $P_{\mathrm{Na}}$ directly in Eq. (31). Multiplying it again by porosity would change the published expression. Treat it as an empirical infiltration level, with no separate sodium mass balance. The correction equals one at zero infiltration or equal conductivities and increases with infiltration when $k_{\mathrm{Na}}>k_0$. In this model porosity and sodium affect redistribution through temperature. They introduce no source of Zr, change of storage volume or direct correction to the mobilities.

For an independent material check at 900 K, $c=0.23$, $\phi=0.40$, $B=0.036$ and $p=0.05$, the formulas give $P=0.238$, $P_c\simeq1.03980$, $k_0\simeq31.14\,\mathrm{W/(m\,K)}$, $k_{\mathrm{Na}}\simeq61.19\,\mathrm{W/(m\,K)}$ and $k\simeq21.54\,\mathrm{W/(m\,K)}$. This is a specified test state, independent of the published final profiles.

### 4.2 Jung source interpretations

**Pin conditions and time.** [Jung, Section 3](paper_Jung_2025#page=5) specifies the radius, discretization, surface temperatures, power and local burnups. The last two columns below give the PALM duration and the resulting end-of-run linear power. EFPD means effective full-power days.

| Pin | Radius (mm) | Surface (K) | Initial power (W/m) | Final burnup | Assumed duration (s) | Final power (W/m) |
| --- | --- | --- | --- | --- | --- | --- |
| DP-81 | 2.17 | 900 | 24000 | 0.036 | 24537600 | 23136 |
| DP-11 | 2.17 | 910 | 25000 | 0.077 | 50383872 | 23075 |

Jung prescribes linear burnup in simulation time and says the simulation was considerably shorter than the experiment ([pp. 5–6](paper_Jung_2025#page=6)). The absolute simulation time is unspecified. The cited 284 EFPD refers to experimental DP-81 irradiation to peak burnup. For comparison with Part 1, retain 284 EFPD as a PALM scenario and scale the DP-11 time by $(0.077/0.036)(24/25)$ to about 583.146667 EFPD. These are assumptions for both parts. The shorter simulation cannot be recovered from the final burnup or the optimized mobility multipliers alone.

At fixed final burnup a change in duration changes the physical time available for transport. For a duration sensitivity, halve the adopted time for each pin’s Baseline, rescale the burnup schedule with it and hold all material parameters fixed. Label the shorter cases as project sensitivities. Use the same duration within every comparison of porosity, sodium or vacancy effects.

**Common material inputs.** Steps 2.2–2.5 and the coupled Part 3 runs use this table with the changes identified for each case. Use the [Part 1 formulas](#31-part-1-model-formulas) and [kinetics input](../problem/uzr/p1_hirschhorn/step1_9_dp11/inputs/kinetics.i) for the exact mixing rules. Only the heat model is replaced in Part 2.

| Quantity | Value or prescription | Source and interpretation |
| --- | --- | --- |
| Molar energies and conversion | Simplified alpha/beta and gamma energies, $f_i=f_{\mathrm m,i}/V_m$ | Jung, Eqs. (23)–(24) and [Appendix A](#appendix-a-sgte-unary-functions-jmol) of this plan. Use alpha-U for the combined phase and bcc U and Zr for gamma. |
| Gas constant | $R=8.31446261815324\,\mathrm{J/(mol\,K)}$ | Molar energy convention |
| Molar volume | $V_m=1.249\times10^{-5}\,\mathrm{m^3/mol}$ | [Jung, Table 2](paper_Jung_2025#page=3) |
| Gamma mixing temperature | 1010 K | Eq. (24). Unary functions retain the local temperature. |
| Interface width and energy | 500 µm and 0.5 J/m² | Jung, Table 2 |
| Gradient coefficient | $\kappa=3l\sigma=7.5\times10^{-4}\,\mathrm{J/m}$ | Jung, Eq. (12) |
| Barrier coefficient | $W=6\sigma/l=6000\,\mathrm{J/m^3}$ | Eq. (12). Add the barrier as an energy density. |
| Phase mobility | $L=2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Jung, Table 2 |
| Alpha/beta switch | Increasing beta weight, midpoint 935.15 K and scale 2 K | Part 1 convention. Jung’s Eqs. (3)–(4) as printed place beta on the cold side, contrary to Fig. 3a. |
| Phase interpolation and barrier | $h=\phi^3(6\phi^2-15\phi+10)$, $g=\phi^2(1-\phi)^2$ | Eq. (7) and Hirschhorn’s double well. Jung’s printed Eq. (8) has a nonzero slope at $\phi=1$. |
| Alpha diffusivity | $\widetilde D_0^\alpha=2.0\times10^{-7}\,\mathrm{m^2/s}$ | [Jung, Table 3](paper_Jung_2025#page=4), activation energy 170000 J/mol |
| Beta diffusivity | $\widetilde D_0^\beta=5.7\times10^{-5}\,\mathrm{m^2/s}$ | Jung, Table 3, activation energy 180000 J/mol |
| Alpha and beta heats | 200000 and 450000 J/mol | Jung, Table 3 with the [PALM flux convention](#21-governing-equations-and-sign-convention) |
| Gamma mobilities | Li (2010), Table 2 evaluated at $c_\gamma,T$ | Inherited Part 1 choice, with the source difference detailed below |
| Gamma heats for U and Zr | +15060 and −105400 J/mol | Rounded Mohanty values and subtraction in Section 3.1 |
| Chemical divisor | $f_M=5$ | Part 1 correction for the simplified energy, applied once to mixed chemical mobility. Jung’s Eq. (13) contains no explicit divisor. |
| Beta diffusivity and gamma atomic mobility factors | $s_{D,\beta}=2.722$, $s_\gamma=9.981$ | [Hirschhorn, Table 2](paper_Hirschhorn_2019#page=7), shared scaling in Step 1.8 |
| Additional thermal factors | $s_{Q,\beta}=0.617$, $s_{Q,\gamma}=1.395$ | Same table. Alpha factors stay at unity. |

Jung invokes Hirschhorn’s optimized mobilities but prints temperature-only Arrhenius forms in Eqs. (19)–(20), with activation energies of 128000 and 195000 J/mol for U and Zr. Table 3 gives no numerical mobility prefactors. Eq. (18) uses a sum of species terms. Retaining Li’s composition dependence, the Part 1 heat signs, the chemical divisor and the shared modifier interpretation makes the heat comparison reproducible within PALM. These choices limit any claim about reconstructing Jung’s kinetics. The [Step 1.8 alternative](../problem/uzr/p1_hirschhorn/step1_8_dp81/ReadMe.md) provides a separate chemical-only interpretation of the gamma multiplier.


**Initial fields and boundaries.** Use a one-dimensional axisymmetric (RZ) radius. Jung’s [Fig. 2](paper_Jung_2025#page=4) labels zero normal derivatives of concentration and phase, while the text specifies zero flux. Use zero **total** Zr flux and $\partial\phi/\partial n=0$ at both ends. Set $\partial T/\partial r=0$ at the center and $T=T_s$ at the surface. Adopt quasi-steady conduction in place of the transient Eq. (25). The paper gives no complete transient thermal-property set.

For DP-81, reconstruct [Fig. 3a](paper_Jung_2025#page=6) separately using the stated uniform $c_0=0.23$, $\phi_0=0.5-0.1u$ and $T_{\mathrm{lin}}=990-90u$ in kelvin. Calculate alpha and beta with the Section 3.1 phase switch. Eq. (33) describes porosity and cannot determine the phase split. The squares in Fig. 3a are end-of-irradiation PIE data.

For the coupled initial state, hold $c_0,\phi_0$ fixed, use $T_s+90(1-u)$ in kelvin as the heat-solver guess and solve the case’s heat balance at $B=0$. Then determine $c_{\alpha\beta},c_\gamma,w$ from KKS partition and equal potentials at that temperature. Save both the paper initialization and the equilibrated heat field. Replacing the prescribed $\phi_0$ with a common-tangent phase fraction would change the initial condition. Transfer $c_0,\phi_0$ and the 90 K temperature difference to DP-11 as explicit assumptions.

**Composition check.** For a constant-volume, closed radial model, the mean atom fraction is

$$

\bar c(t)=\frac{2}{r_0^2}\int_0^{r_0}r\,c(r,t)\,\mathrm dr
=2\int_0^1 u\,c(u,t)\,\mathrm du .

$$

A preliminary integration of the prediction paths in [Fig. 5a](paper_Jung_2025#page=7) and [Fig. 6a](paper_Jung_2025#page=8) gives about 0.225 for each curve. This is close to the 0.22476 obtained by converting nominal 10 wt.% Zr using the adopted molar masses. Keep 0.23 as the stated input. Repeat the DP-81 Baseline with $c_0=0.225$ as a separate sensitivity. Report the source mean, initial inventory and simulated drift separately. A difference between two initial inventories cannot be removed by redistributing Zr in a closed domain.

**Numerical controls.** Jung specifies 1000 elements and adaptive implicit stepping. Use linear elements, BDF2, Newton/MUMPS and the Step 1.9 starting controls of 10 s initial step and 100000 s cap for the long runs. Save the initial state, each active ramp endpoint and the final state. Synchronize the solver to the burnup times, including any change of duration. For the adopted times the checkpoints are

| Pin | 1 at.% (s) | 1.5 at.% (s) | End (s) |
| --- | --- | --- | --- |
| DP-81 | 6816000 | 10224000 | 24537600 |
| DP-11 | 6543360 | 9815040 | 50383872 |

Compare the principal cases of each coupled step with 2000 elements, a 5 s initial step and a 50000 s cap. For the DP-81 Baseline also vary mesh and time cap separately as in Step 1.9. Record accepted time steps, cutbacks and extrema over time. [Part 1’s sensitivity study](../problem/uzr/p1_hirschhorn/ReadMe.md#5-dp-81-mesh-and-time-step-studies) found transient phase overshoot and nonmonotone changes under time refinement. Report any overshoot and its effect on $P$ and $k$ without silently clipping saved fields.

### 4.3 Steps

#### Step 2.1 — Heat balance with prescribed conductivity

##### 1. New physical mechanisms or factors

Isolate Jung’s uniform heat source in the stationary radial equation. Prescribe $k(r)$ independently for each case. There are no composition or phase equations in this step.

##### 2. Model setup

Use DP-81 at $B=0.036$, $T_s=900\,\mathrm K$ and $r_0=0.00217\,\mathrm m$. Compare 1000 and 2000 linear elements. Retain a constant-conductivity calculation as an analytic check.

##### 3. Parameters and sources

Use 23136 W/m after the burnup reduction, or approximately $1.56394\times10^9\,\mathrm{W/m^3}$. For positive $k(r)$ and uniform $\dot q$, radial integration gives the independent reference

$$

\begin{aligned}
-k(r)\frac{\mathrm dT}{\mathrm dr}&=\frac{\dot q\,r}{2},\\
T(r)-T_s&=\frac{\dot q}{2}\int_r^{r_0}\frac{s}{k(s)}\,\mathrm ds
=\frac{q'_0(1-B)}{2\pi}\int_u^1\frac{v}{k(r_0v)}\,\mathrm dv .
\end{aligned}

$$

For constant $k$, $T(0)-T_s=q'_0(1-B)/(4\pi k)$. Compare the integrated source and outward surface heat flow per unit length, $-2\pi r_0 k(r_0)T'(r_0)$, with the prescribed line power.

##### 4. Paper data to reproduce

Pair the black Baseline and red zero-porosity conductivity curves of [Jung, Fig. 5c](paper_Jung_2025#page=7) with their own Fig. 5b temperature curves. Convert W/(mm·K) to W/(m·K) by multiplying by 1000. Convert normalized radius to metres once. The temperature curves are comparison data only.

| Fig. 5 series | Approximate center conductivity in W/(m·K) | Center temperature read from panel b (K) | Center temperature from panel c and the integral (K) |
| --- | --- | --- | --- |
| Baseline | 15.4 | 976.7 | 976.7 |
| Zero porosity | 40.0 | 943.4 | 943.4 |

These are approximate checks of the local PDF artwork. To repeat the calculation, transform each path to page coordinates, calibrate the axes from the ticks at $u=0,1$ and the labeled vertical limits, interpolate $k$ linearly between vertices and integrate $u/k$ by quadrature. The table uses 10001 evenly spaced radii. This checks geometry, units and power normalization independently of the conductivity correlation.

##### 5. Other points requiring attention

The red path in Fig. 5c crosses the plot ceiling of 0.050 W/(mm·K) near $u=0.983$. The supplied PDF retains path coordinates up to the surface behind the clipping boundary. The full-radius estimate above uses that continuation, which ends near 0.0512 W/(mm·K). Mark those points separately, retain the clip boundary and show the overlay on the visible domain.

With visible data alone, compare $T(r)-T(r_b)$ using the integral up to the last common radius $r_b$. The unknown contribution from the outer annulus then cancels. Do not impose 900 K at $r_b<r_0$, extend the last visible value to the surface or claim an absolute center temperature from the truncated curve.

#### Step 2.2 — Dense alloy without porosity or sodium

##### 1. New physical mechanisms or factors

Replace the prescribed conductivity with $k_0(T,c)$ and restore coupled redistribution. This is the dry, fully dense control for Steps 2.3–2.4.

##### 2. Model setup

Use the fresh DP-81 fields, boundaries, power history and numerical controls in [Section 4.2](#42-jung-source-interpretations). Retain the optimized Part 1 transport factors. The changes from Step 1.8 also include initial fields, surface temperature and heat source, so their combined effect cannot be attributed to $k_0$ alone.

##### 3. Parameters and sources

Use [Section 4.1](#41-jung-conductivity-porosity-and-sodium-formulas) with $P=p=0$ throughout. Verify the constitutive calculation first at fixed uniform composition by comparing the nonlinear heat solution with

$$

\int_{T_s}^{T(r)} k_0(\tau,c_0)\,\mathrm d\tau
=\frac{\dot q}{4}(r_0^2-r^2).

$$

Then evaluate $k_0$ directly at the published zero-porosity $c(u),T(u)$ before comparing with a fully evolving solution. Keep these evaluations separate from the solver input.

##### 4. Paper data to reproduce

Compare the reconstructed initial fields with Fig. 3a and the final $c,T,k,\phi$ profiles with the red curves in [Fig. 5a–d](paper_Jung_2025#page=7). Panels 5a and 6a plot fractions on a zero-to-one basis despite the at.% label. For example, 0.30 denotes 30 at.%. Panel d shows $\eta_\gamma$.

##### 5. Other points requiring attention

Fig. 5 identifies the constant porosities but leaves their sodium history unspecified. At the red curve’s center, $c\simeq0.309$ and $T\simeq943.4\,\mathrm K$ give $k_0\simeq29.7\,\mathrm{W/(m\,K)}$ with the stated interpretation. Fig. 5c indicates about 40.0 W/(m·K). Even inserting $p=0.05$ in Eq. (31) at $P=0$ gives about 30.7 W/(m·K). Preserve this discrepancy and the source units. The difference is already present at fixed state, before uncertainties in the redistribution time or kinetics enter.


#### Step 2.3 — Porosity without sodium

##### 1. New physical mechanisms or factors

Multiply $k_0$ by $(1-P)^{1.5}$. Vary porosity independently of sodium first, then allow the local phase field to influence temperature through porosity.

##### 2. Model setup

Start each DP-81 run from the fields in Section 4.2 at zero burnup. Recompute the initial heat field and KKS partition for each conductivity. Use Step 2.2 as the zero-porosity control.

##### 3. Parameters and sources

| Case | Porosity history | Sodium target | Basis |
| --- | --- | --- | --- |
| Dense control | $P=0$ | 0 | Step 2.2 |
| Constant series | $P=0.10,\,0.20,\,0.30$ | 0 | Jung, Section 4. Use each fixed value from initialization. |
| Phase-dependent, dry | $P=s_P(B)(0.13+0.27\phi)$ | 0 | Jung, Eq. (33) with the Section 4.1 ramp |

The paper describes constant cases and a separate burnup ramp. Applying the constant values from the start is a choice about their history. The phase-dependent dry case is a PALM control. It isolates the subsequent effect of adding sodium.

##### 4. Paper data to reproduce

Plot the complete constant series against the corresponding curves in [Jung, Fig. 5a–d](paper_Jung_2025#page=7). Show the dry phase-dependent calculation separately. The solid black reference includes 5% sodium and belongs to Step 2.4.

##### 5. Other points requiring attention

Report changes in center Zr, center temperature rise $T(0)-T_s$, the extent of the central gamma region and the depleted zone relative to the dense control. Track $P$ through saturation and compare $k/k_0$ with the imposed reduction at the same local state. Save the response to mesh and time changes. Do not infer a universal porosity dependence from two runs that also differ in sodium.

#### Step 2.4 — Sodium infiltration and the DP-81 Baseline

##### 1. New physical mechanisms or factors

Apply the sodium correction to phase-dependent porosity. There are two contributions to the change in conductivity. Sodium changes $P_c$ directly and the evolving temperature can change the phase fractions and hence $P$.

##### 2. Model setup

Use fresh DP-81 cases with the same inputs as the dry phase-dependent calculation. Start infiltration at 1 at.% burnup, reach the target at 1.5 at.% and keep that level through 3.6 at.%. Reuse the dry result when its inputs coincide and verify the sodium implementation at zero target.

##### 3. Parameters and sources

| Case | Porosity | Target $p$ | Comparison |
| --- | --- | --- | --- |
| Dry control | Phase-dependent | 0 | Step 2.3 |
| Baseline | Phase-dependent | 0.05 | Jung, Fig. 3b and black curves in Figs. 5–6 |
| Sodium series | Phase-dependent | 0.25 and 0.50 | Jung, Fig. 6, blue and green curves respectively |
| Constant-porosity sensitivity | 0.10, 0.20 and 0.30 | 0.05 | Alternative interpretation of Fig. 5, paired with the dry series |

The last row tests the assumption that sodium remained at the Baseline setting during the porosity study. For $P=0$, Eq. (31) can still change conductivity if $P_{\mathrm{Na}}>0$ even though there are no pores to fill. Keep this as the algebraic check in Step 2.2. The physical dense control has zero infiltration.

##### 4. Paper data to reproduce

Use [Jung, Fig. 3b](paper_Jung_2025#page=6) for DP-81 Zr and all three phase fractions. Use [Fig. 5](paper_Jung_2025#page=7) to finish the porosity comparison and [Fig. 6a–d](paper_Jung_2025#page=8) for $c,T,k,\eta_\gamma$ at all three sodium levels. Compare the experimental squares with the calculated Zr profile separately. The same Baseline and experimental series appear in multiple panels. Count them once.

##### 5. Other points requiring attention

As in Step 2.2, evaluate the conductivity at the published states before comparing coupled predictions. The following center values use Fig. 6a, b and d as inputs to Section 4.1 at $B=0.036$. All three conductivity columns are in W/(m·K). Differences are calculated minus plotted, using unrounded path readings.

| Sodium target | Zr fraction | Temperature (K) | Gamma fraction | Calculated conductivity | Fig. 6c | Difference |
| --- | --- | --- | --- | --- | --- | --- |
| 5% | 0.469 | 976.7 | 1.000 | 12.4 | 15.4 | −2.9 |
| 25% | 0.473 | 961.9 | 0.819 | 16.6 | 21.1 | −4.5 |
| 50% | 0.406 | 955.8 | 0.651 | 23.2 | 27.3 | −4.1 |

Report the corresponding radial differences with the coefficients fixed. For changes in composition and temperature, identify the 5% Baseline as the reference. Relative to it, the zero-porosity curve in Fig. 5 is lower at the center by about 0.160 in atom fraction and 33 K. The 50% sodium curve in Fig. 6 is lower by about 0.064 and 21 K. These changes are about 16 and 6.4 atomic percentage points, respectively. Preserve the [abstract’s](paper_Jung_2025#page=1) separate statements of 0.17 at.% and 0.7 at.% and flag the inconsistency. Use the calibrated curves for profile comparisons.

Include the dry control, the near-surface decline and the separate initial-composition and duration sensitivities from Section 4.2.

#### Step 2.5 — DP-11 and the two-pin comparison

##### 1. New physical mechanisms or factors

Transfer the Baseline to DP-11 without refitting. The changes are the operating conditions, burnup history and assumed duration.

##### 2. Model setup

Use the fresh DP-11 state of Section 4.2, 910 K at the surface, 25000 W/m initially, $B_{\mathrm{end}}=0.077$ and 50383872 s. The transferred linear heat guess is 1000 K at the center and 910 K at the surface.

##### 3. Parameters and sources

Retain the Part 2 material table, phase-dependent porosity and 5% target with the same burnup knots. [Jung, Sections 3–4](paper_Jung_2025#page=6) give the DP-11 operating inputs and a common Baseline. The DP-11 initial profiles and absolute calculation time are project choices.

##### 4. Paper data to reproduce

[Jung, Fig. 4](paper_Jung_2025#page=6) supplies predicted Zr and alpha, beta and gamma fractions plus DP-11 PIE symbols. Report $T,k,P,P_c$ as calculated fields. Fig. 4 contains no DP-11 temperature or conductivity curve.

##### 5. Other points requiring attention

Use the [common profile definitions](#6-reference-data-preparation) for both pins. Give DP-11 its own duration and discretization sensitivities. Summarize the two Baselines and controls in the [Part 2 report](../problem/uzr/p2_jung/README.md). Compare with Steps 1.8–1.9 as context, listing the changes in composition, initialization, surface temperature, source and conductivity. Reserve claims about individual effects for matched cases.

## 5. Part 3: Irradiation-enhanced chemical diffusion

[Wen (2022)](paper_Wen_2022) compares DP-81 calculations with and without irradiation. Test that contrast under Wen’s prescribed temperature profile. Separately, apply the same enhancement law to both Part 2 pins with coupled heat flow. The first comparison addresses the change shown in Wen’s figures. The second tests the effect of replacing selected fitted factors in PALM.

### 5.1 Wen enhancement formula

From [Wen, Eqs. (17)–(24)](paper_Wen_2022#page=4), let $C_v^e$ be the equilibrium vacancy fraction, $C_v^r$ the excess due to irradiation and $C_v$ the total. At the local absolute temperature,

$$

\begin{aligned}
C_v^e(T)&=A_v\exp\left(-\frac{E_v^f}{k_BT}\right),\qquad C_v=C_v^e+C_v^r,\\
\xi(T)&=\frac{C_v}{C_v^e}=1+\frac{C_v^r}{A_v}\exp\left(\frac{E_v^f}{k_BT}\right),\\
M_c^I&=\xi(T)\,M_c^{0},\qquad
\mathbf J=-\xi(T)\,M_c^{0}\,\nabla w+M_T\,\frac{\nabla T}{T}.
\end{aligned}

$$

Here $M_c^{0}$ denotes the unenhanced **mixed** chemical mobility evaluated at the current state with the Part 1 chemical divisor already applied. Evaluate the factor once at each material point. Keep it inside the divergence of the chemical flux. When $T$ varies, replacing $\xi\,\nabla w$ by $\nabla(\xi w)$ would introduce an additional $w\,\nabla\xi$ term.

| Input | Value | Source or use |
| --- | --- | --- |
| Formation energy $E_v^f$ | 1.20 eV | Wen, text after Eq. (23), citing Vizoso and Deo |
| Prefactor $A_v$ | 1 | Wen’s suggested dimensionless value |
| Excess vacancy fraction $C_v^r$ | $7.04\times10^{-7}$ | Wen, discussion after Eq. (24), used as a constant under irradiation |
| Control excess fraction | $C_v^r=0$ | Leaves equilibrium vacancies and gives $\xi=1$ |
| Boltzmann constant $k_B$ | $8.617333262145\times10^{-5}\,\mathrm{eV/K}$ | Consistent with the per-vacancy energy. Retain $R$ for molar activation energies. |

Wen’s rate-theory estimate refers to 30 kW/m and approximately 1000 K. Interpret it as the irradiation-created excess in Eq. (17). Using it at the DP-81 and DP-11 powers is an approximation. Keep it fixed within each enhanced calculation, including the first transport step. The estimate alone supplies no scaling law with local power or accumulated burnup.

For $C_v^r>0$, increasing temperature raises the equilibrium fraction and **reduces the relative enhancement**. The absolute mobility also depends on its thermally activated base value. The local derivative and material values follow directly from the equations.

$$

\frac{\mathrm d\xi}{\mathrm dT}=-\frac{E_v^f}{k_BT^2}(\xi-1).

$$

| Temperature (K) | $C_v^e$ | $\xi$ |
| --- | --- | --- |
| 900 | $1.907\times10^{-7}$ | 4.692 |
| 910 | $2.260\times10^{-7}$ | 4.115 |
| 988 | $7.565\times10^{-7}$ | 1.931 |
| 1000 | $8.959\times10^{-7}$ | 1.786 |

Check these values and the zero-excess limit independently of the solver. In coupled cases retain the temperature derivative of the product in the AD material. At fixed fields check $M_c^I=\xi M_c^{0}$ directly, including states where division by a vanishing mobility would be undefined. The thermal coefficient and phase mobility have no explicit vacancy multiplier.

### 5.2 Wen source interpretations

**Kinetic controls.** In the Part 1 implementation, the factors 2.722 and 9.981 enter both chemical and thermal transport. Removing them changes both terms even though Wen’s Eq. (24) changes only one. The following cases separate the two operations. For each row use the same energies, phase definitions and temperature conventions as in Section 4.2. Alpha factors remain one.

| Coupled case | Beta diffusivity factor | Gamma atomic mobility factor | Additional beta and gamma thermal factors | Chemical factor after mixing |
| --- | --- | --- | --- | --- |
| Part 2 Baseline | 2.722 | 9.981 | 0.617 and 1.395 | 1 |
| Zero-excess control | 1 | 1 | 0.617 and 1.395 | 1 |
| Vacancy enhancement | 1 | 1 | 0.617 and 1.395 | $\xi(T)$ |

Set both shared factors to one in **both** new runs, including their contributions to the beta and gamma thermal terms. In the [Step 1.9 parameter convention](../problem/uzr/p1_hirschhorn/step1_9_dp11/inputs/parameters.i), keep `gamma_thermal_multiplier_value` synchronized with `s_gamma_value`. Retain the separate thermal factors as a PALM choice. The enhanced case still contains fitted thermal parameters.

- Compare enhanced and zero-excess runs to isolate the vacancy term. Their $M_T$ functions are identical at the same state. Their evolved thermal fluxes can differ as temperature, phase and composition change.
- Compare the zero-excess control to Part 2 to show the effect of removing the shared factors.
- Compare the enhanced result to Part 2 to evaluate the entire replacement. This difference includes the change in thermal transport. Do not multiply the fully fitted chemical mobility by $\xi$ in these cases.

**Scope of the Wen comparison.** Equations (1)–(4) and (24) place $\xi$ on chemical mobility. The following choices document where PALM differs from the full [Wen model](https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2022.950785/full).

| Topic | Wen (2022) | PALM comparison |
| --- | --- | --- |
| Interface mobility and energy | [Eqs. (6), (9)](paper_Wen_2022#page=3) use activated $L$ and a composition-gradient penalty in addition to the phase gradient. Table 2 explores interface parameters. | Keep constant $L$, $\kappa_c=0$ and the Part 1 interface parameters. The paper gives no numerical $L_0$ and specifies only the order of $\kappa_c$. |
| Free energies | Eqs. (10)–(11) differ in the U reference and show both 988.4 and 998.4 in gamma mixing terms. | Use Section 3.1, including 1010 K for gamma mixing, throughout each pair. |
| Diffusion and thermal transport | [Eqs. (26)–(31) and Table 1](paper_Wen_2022#page=5) omit the Part 1 alpha/beta concentration prefactor in Eqs. (26) and (30), use Arrhenius gamma mobilities and sum the gamma heat terms. | Keep the Part 1 concentration factors, Li mobilities, heat values and signs, and single chemical divisor. Table 1 does not specify the gamma mobility prefactor in Eq. (28). |
| Alpha and beta labels | The discussion puts beta above the transition. The printed switch and the figure legends need separate checks. | Use the increasing beta switch in Section 3.1. Preserve each source legend and document any relabeling as a separate interpretation. |

### 5.3 Steps

#### Step 3.1 — DP-81 with and without excess vacancies

##### 1. New physical mechanisms or factors

Introduce the local vacancy factor. Run one pair under a prescribed temperature and one pair with temperature feedback. In each pair the only deliberate change is $C_v^r$.

##### 2. Model setup

| Input | Short DP-81 comparison | Coupled DP-81 comparison |
| --- | --- | --- |
| Operating conditions | [Wen, Simulation methods](paper_Wen_2022#page=6) | Step 2.4 Baseline |
| Geometry | 2170 µm radial RZ domain | Same radius and geometry |
| Uniform initial atom fraction | 0.225 from [Wen, discussion of the fuel surface](paper_Wen_2022#page=9) | 0.23 |
| Temperature | Prescribed radial curve, about 988 K at center and 900 K at surface | Solved with 900 K surface and 24000 W/m initial linear power |
| Duration | 130000 s | 24537600 s with final burnup 0.036 |
| Initial phase and partition | Local phase equilibrium at the prescribed temperature, followed by KKS partition as in Step 1.5 | Section 4.2 |
| Heat, porosity and sodium | No heat equation or burnup schedule | Phase-dependent porosity and 5% target |
| Mesh and stepping | 2170 elements, implicit BDF2 with 1 s initial step and 1000 s cap | Section 4.2 |

The local equilibrium phase initialization and adaptive controls in the short pair are PALM choices. Wen used an explicit finite-difference method, 2170 elements and a fixed 1 s step. Retain natural zero total solute flux and zero normal phase gradient at both ends. Repeat the short pair with a 500 s cap and assess mesh dependence separately. A time-step study for the much longer coupled run cannot establish resolution of the short transient.

##### 3. Parameters and sources

Use Section 5.1 in both pairs. For the short pair set all four Part 1 fitted multipliers to unity, keeping the common base kinetics and chemical divisor. For the coupled pair use the last two rows of Section 5.2 and compare with the saved Step 2.4 Baseline. Use its verified inputs and initial state, never its final irradiated fields.

Reconstruct a smooth prescribed $T(r)$ from the orange curve in Wen’s Fig. 2, using its right axis, the 900 K surface and center symmetry. Check the reconstruction against the orange curve in Fig. 3. Store coordinates, derivatives, fitting method and residuals. Use a single temperature field in both short calculations. Wen attributes this input to Yacout et al. (1996). The prescribed field is an input check only.

##### 4. Paper data to reproduce

Use [Wen, Fig. 2](paper_Wen_2022#page=7) for the zero-excess calculation and **Fig. 3** for the enhanced calculation. Compare the full Zr and phase profiles and their enhanced-minus-control differences on the common domain. Compare the experimental squares separately. Fig. 4 gives model context and repeats the enhanced Zr result. For the long pair, use the Step 2.4 results, Jung’s Baseline profiles and DP-81 PIE. Do not compare the 284 EFPD calculation to Fig. 3 as a matched-duration experiment.

##### 5. Other points requiring attention

Wen’s horizontal axis is radius in µm. The left axis gives fractions and the right axis gives kelvin. Gamma is red in both panels. Fig. 2 labels green as alpha and blue as beta. Fig. 3 labels green as beta and blue as alpha. Store the printed labels and colors per figure. Compare $c$, $\eta_\gamma$ and $\eta_\alpha+\eta_\beta$ without resolving the label conflict. For separate alpha and beta curves, show the literal legend and identify any alternate assignment based on Wen’s hot-beta, cold-alpha description. Do not silently swap curves to improve agreement.

Save $C_v^e$, $\xi$, $M_c^{0}$, $M_c^I$, $M_T$ and both radial flux contributions. Report the initial, intermediate and final Zr profiles at matched times within each pair. Include the center, depleted region and the 1700–2000 µm interval discussed by Wen. A relative increase in $M_c$ need not produce a larger local Zr enrichment because chemical and thermal fluxes can oppose one another.

#### Step 3.2 — Transfer to DP-11

##### 1. New physical mechanisms or factors

Transfer the coupled vacancy comparison to DP-11. Apply the same excess fraction, thermal multipliers and constitutive laws without fitting DP-11.

##### 2. Model setup

Use Step 2.5’s fresh state and controls. Retain 2170 µm, $c_0=0.23$, a 910 K surface, 25000 W/m initial power, 5% sodium target, $B_{\mathrm{end}}=0.077$ and the assumed duration of 50383872 s. Resolve the burnup knots from Section 4.2 in both runs.

##### 3. Parameters and sources

Use the complete coupled comparison in [Section 5.2](#52-wen-source-interpretations) with Step 2.5 as the fitted reference. The control has zero irradiation-induced excess. The enhanced run takes $C_v^r=7.04\times10^{-7}$ from Wen. No DP-11 vacancy concentration is inferred from the power ratio.

##### 4. Paper data to reproduce

Compare the two new solutions and the fitted Step 2.5 result against [Jung, Fig. 4](paper_Jung_2025#page=6), with separate differences for the modeled profiles and experimental Zr points. Wen provides the vacancy law and DP-81 comparison only. The DP-11 application is a PALM prediction.

##### 5. Other points requiring attention

Repeat the material and numerical checks from Step 3.1 under DP-11 conditions. In the [Part 3 report](../problem/uzr/p3_wen/README.md), show the two pins’ coupled comparisons side by side and the short DP-81 comparison separately. Include the radial range of $\xi$, absolute mobilities, fluxes, composition and phase changes, temperature feedback, conservation, final times and refinement differences. State the limitations of using a constant excess vacancy fraction at two different powers.

## 6. Reference-data preparation

### 6.1 Source coordinates and provenance

Keep each source panel, calibration, coordinates, units, digitization method and exclusions under the owning step’s `reference/`. Preserve both source and converted coordinates. In the local PDFs, Jung Figs. 5–6 contain vector curves. Jung Figs. 3–4 and Wen Figs. 2–4 use embedded images. For vectors retain the path transform, clipping limits, color and dash pattern. For images retain pixel coordinates and reading uncertainty. Record gaps from overlaps and exclude legend samples. Treat repeated depictions of a measurement as one series.

| Reference | Coordinates and units | Provenance of experimental Zr symbols |
| --- | --- | --- |
| Hirschhorn (2019), Figs. 4–5 | Follow the existing Step 1.8–1.9 calibrations | Hofman et al. (1996), as reproduced by Hirschhorn |
| Jung (2025), Figs. 3, 5 and 6 | Normalized radius, atom and phase fractions, K, W/(mm·K) where plotted | DP-81, Chang et al. (1994), Fig. II.2 as cited in the captions |
| Jung (2025), Fig. 4 | Normalized radius and fractions | DP-11, Chang et al. (1994), Fig. II.3 as cited in the caption |
| Wen (2022), Figs. 2–3 | Radius in µm, fractions on the left, K on the right | DP-81, Hofman et al. (1996), Fig. 7 as identified by Wen |

These are readings from secondary figures. Keep author-specific digitizations separate even when they refer to the same fuel pin. Record shared provenance before drawing conclusions from agreement across papers.

### 6.2 Common profile definitions

- **Profiles.** Compare each calculated curve with the corresponding published prediction over their shared resolved intervals. Give signed differences in physical units. For experimental points evaluate PALM at each resolved radius, retain scatter and report residuals separately. Neither extrapolate missing endpoints nor select data using the simulated profile.
- **Errors.** For a radial profile $y$, let $D$ be the union of the shared intervals in $u$. Report the coverage and the root-mean-square difference below. Give point counts for discrete data and use a separate pointwise RMS for those data. Do not normalize by a near-zero local value.
- **Markers.** Retain the first outward descending $\phi=0.75$ crossing for a central gamma region and the alpha/beta equality with nonzero non-gamma fraction. Report absent or multiple crossings, bracketing intervals, and any zone lines drawn by the authors separately. Report the interior depleted region and surface decline separately. Give a span for a flat minimum.
- **Numerical diagnostics.** Use the RZ measure for inventory and integrated power. Preserve transient extrema, weak KKS residuals, final times and measured mesh/time differences. Check positive conductivity, finite material values, valid logarithm arguments and nonzero denominators. Keep source reading uncertainty distinct from numerical error and experimental scatter.

$$

\Delta y(u)=y_{\mathrm{PALM}}(u)-y_{\mathrm{source}}(u),\qquad
E_{\mathrm{RMS}}=\left(\frac{\int_D [\Delta y(u)]^2\,\mathrm du}{\int_D\mathrm du}\right)^{1/2}.

$$

Use the unweighted radial measure above for profile comparisons. Explicitly label any area-weighted statistic. Give differences in atom fraction or multiply by 100 to report atomic percentage points. For changes in center temperature use $T(0)-T_s$ and identify the reference case for any ratio.

The [workflow](#25-directory-layout) keeps extraction, input preparation, execution, analysis and plotting separate. Regenerate figures from stored analysis and reference tables. Document every program, module and test in the final script reference of the affected `ReadMe.md`.

## 7. References and files

Local PDF links are relative to `palm/doc/`. Page links refer to pages of those files.

| Paper label | Full paper title | Publication / local file |
| --- | --- | --- |
| Hirschhorn (2019) | A study of constituent redistribution in U–Zr fuels using quantitative phase-field modeling and sensitivity analysis | Journal of Nuclear Materials 523, 143–156; [PDF](paper_Hirschhorn_2019) |
| Hirschhorn (2020) | Reexamination of a U-Zr diffusion couple experiment using quantitative phase-field modeling and sensitivity analysis | Journal of Nuclear Materials 529, 151929; [PDF](paper_Hirschhorn_2020) |
| Quaini (2018) | Contribution to the thermodynamic description of the corium – The U-Zr-O system | Journal of Nuclear Materials 501, 104–131; [PDF](paper_Quaini_2018) |
| Li (2010) | Computational study of atomic mobility for the bcc phase of the U–Pu–Zr ternary system | Journal of Nuclear Materials 407, 220–227; [PDF](paper_Li_2010) |
| Mohanty (2011) | Thermotransport in gamma (bcc) U–Zr alloys: A phase-field model study | Journal of Nuclear Materials 414, 211–216; [PDF](paper_Mohanty_2011) |
| Kim (2014) | Thermal conductivities of actinides (U, Pu, Np, Cm, Am) and uranium-alloys (U–Zr, U–Pu–Zr and U–Pu–TRU–Zr) | Journal of Nuclear Materials 445, 272–280; [PDF](paper_Kim_2014) |
| Galloway (2015) | Modeling constituent redistribution in U–Pu–Zr metallic fuel using the advanced fuel performance code BISON | Nuclear Engineering and Design 286, 1–17; [PDF](paper_Galloway_2015) |
| Jung (2025) | Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration | Annals of Nuclear Energy 224, 111679; [PDF](paper_Jung_2025) · [Publisher](https://www.sciencedirect.com/science/article/abs/pii/S0306454925004967) |
| Wen (2022) | A phase-field model with irradiation-enhanced diffusion for constituent redistribution in U-10wt%Zr metallic fuels | Frontiers in Materials 9, 950785; [PDF](paper_Wen_2022) · [Full text](https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2022.950785/full) |

The local papers identify the following indirect sources. The immediate graphical references for this plan are the reproductions listed in [Section 6.1](#61-source-coordinates-and-provenance).

- [Chang et al. (1994), *Integral Fast Reactor Program annual progress report, FY 1994*](https://doi.org/10.2172/100272) is the source credited for the PIE plots by Jung.
- [Hofman, Hayes and Petri (1996), *Temperature gradient driven constituent redistribution in U–Zr alloys*](https://doi.org/10.1016/0022-3115(95)00129-8) is cited for the DP-81 irradiation duration by Jung and for measurements by Hirschhorn and Wen.
- [Yacout et al. (1996), *Average irradiation temperature for the analysis of in-pile integral measurements*](https://doi.org/10.13182/NT96-A35275) is credited by Wen for the prescribed temperature.
- [Dinsdale (1991)][A-Dinsdale], Calphad 15, 317–425, underlies the SGTE reference. Appendix A identifies the retained PURE5.1 coefficients.

The PALM [header](../include/kernels/ADThermalMigration.h), [implementation](../src/kernels/ADThermalMigration.C) and [regression cases](../test/tests/kernels/ad_thermal_migration/) define the thermal transport kernel. The sibling MOOSE checkout contains `moose/modules/phase_field/test/tests/KKS_system/kks_example_split.i` and `moose/modules/heat_transfer/test/tests/code_verification/cylindrical_test_no1.i`.

Axial variation, ternary chemistry, mechanics, explicit fission gas evolution and defect-rate equations remain outside this plan.

## Appendix A: SGTE unary functions (J/mol)

These are pure-element Gibbs energies relative to the same element's standard-element-reference enthalpy at 298.15 K, not relative to the stable phase's Gibbs energy at the current temperature. Here $T$ is the numerical temperature in kelvin and $\ln$ denotes the natural logarithm. The intervals below are polynomial definition intervals, including metastable extensions; they are not phase-stability intervals. Quaini (2018) explicitly adopts this SGTE/HSER convention on journal p. 112 (PDF p. 9). [Source: Quaini (2018)](paper_Quaini_2018#page=9).

**Immediate numerical source:** the official [Thermo-Calc PURE5 download][A-download], retrieved 2026-10-28. The archive's `linux/PURE5/PURE5setup.TDB` identifies the release as **PURE5.1, June 2010**, based on SGTE unary v5.0 (2 June 2009). The underlying bibliographic reference is [Dinsdale (1991)][A-Dinsdale]. These coefficients have been checked against the downloaded database, not against an uninspected copy of the original 1991 tables. The final column identifies the exact entry after each expression.

| Function | Phase | Definition interval (K) | Expression | Direct source in the downloaded archive |
| --- | --- | --- | --- | --- |
| $G^{\alpha\text{-U}}$ (`GHSERUU`) | orthorhombic alpha-U | $298.15\le T<955$ | $-8407.734+130.955151T-26.9182\,T\ln T+1.25156\times10^{-3}T^2-4.42605\times10^{-6}T^3+38568/T$ | [A-F], `FUNCT GHSERUU`, lines 1959–1960 |
| | | $955\le T\le3000$ | $-22521.8+292.121093T-48.66\,T\ln T$ | [A-F], `FUNCT GHSERUU`, line 1961 |
| $G^{\beta\text{-U}}$ (`GTETUU` in Quaini) | tetragonal beta-U | $298.15\le T<941.5$ | $-5156.136+106.976316T-22.841\,T\ln T-1.084475\times10^{-2}T^2+2.7889\times10^{-8}T^3+81944/T$ | [A-P], `PARAM G(TETRAGONAL_U,U)`, lines 2390–2391 |
| | | $941.5\le T\le3000$ | $-14327.309+244.16802T-42.9278\,T\ln T$ | [A-P], `PARAM G(TETRAGONAL_U,U)`, line 2392 |
| $G^{\gamma\text{-U}}$ (`GBCCUU`) | bcc gamma-U | $298.15\le T<1049$ | $-752.767+131.5381T-27.5152\,T\ln T-8.35595\times10^{-3}T^2+9.67907\times10^{-7}T^3+204611/T$ | [A-F], `FUNCT GBCCUU`, lines 1967–1968 |
| | | $1049\le T\le3000$ | $-4698.365+202.685635T-38.2836\,T\ln T$ | [A-F], `FUNCT GBCCUU`, line 1969 |
| $G^{\alpha\text{-Zr}}$ (`GHSERZR`) | hcp alpha-Zr | $130\le T<2128$ | $-7827.595+125.64905T-24.1618\,T\ln T-4.37791\times10^{-3}T^2+34971/T$ | [A-F], `FUNCT GHSERZR`, lines 2100–2101 |
| $G^{\beta\text{-Zr}}$ (`GBCCZR`) | bcc beta-Zr | $298.15\le T<2128$ | $-525.539+124.9457T-25.607406\,T\ln T-3.40084\times10^{-4}T^2-9.729\times10^{-9}T^3+25233/T-7.6143\times10^{-11}T^4$ | [A-F], `FUNCT GBCCZR`, lines 2111–2113 |

[A-F]: unary_audit/PURE5funct_SEQ.TDB "Official PURE5.1 function definitions, Linux archive member"
[A-P]: unary_audit/PURE5param.TDB "Official PURE5.1 phase parameter definitions, Linux archive member"
[A-download]: https://thermocalc.com/wp-content/uploads/Documentation/Databases/pure5.zip
[A-Dinsdale]: https://doi.org/10.1016/0364-5916(91)90030-N

The archive stores beta-U directly as a phase parameter; `GTETUU` is the name used by Quaini, Appendix D, p. 124, rather than a `FUNCT` entry in this particular archive. The Zr functions have additional branches above 2128 K, omitted because the current implementation is restricted to $298.15\le T<2128$. Do not extrapolate the listed Zr polynomials above their upper limit. Sources: [A-F], [A-P], [Quaini (2018), Appendix D](paper_Quaini_2018#page=21).

**Use of the functions.** Respect each polynomial interval, including metastable extensions. A polynomial breakpoint is not necessarily an equilibrium transition temperature. Keep source-coefficient checks and continuity/common-tangent calculations in the audit reports rather than treating them as new coefficient sources.

The existing audit program is `doc/unary_audit/check_unary.py`. Its numerical output is stored in [audit results](unary_audit/audit_results.json) and [coefficient checks](unary_audit/coefficient_checks.csv).

**Why Jung’s appendix is not the coefficient source.** Jung (2025)’s appendix contains missing temperature factors in logarithmic terms and inconsistent Zr expressions. Use the versioned PURE5.1 functions above, following Quaini (2018)’s SGTE convention, and document this source choice when reusing them.
