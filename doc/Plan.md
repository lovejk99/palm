# U–Zr Constituent Redistribution: Simulation and Reproduction Plan

## 1. Purpose and reading guide

Build the model progressively: isothermal diffusion, phase separation, thermal migration, heat conduction, published kinetic modifiers, porosity/sodium effects, and irradiation-enhanced diffusion.

**Scope of this revision:** reorganize Step 1.4 onward into the same five categories: new mechanisms or factors; model setup; parameters and sources; paper data to reproduce; other points requiring attention. Steps 1.1–1.3 retain their existing detailed scope. Simulation files and completed results are not changed by this documentation revision.

For the revised steps, this document states what to calculate and compare. Numerical outcomes, error tables, extraction diagnostics, test outcomes and execution commands belong in the corresponding `ReadMe.md`. Do not define reproduction pass criteria or give an overall reproduction verdict; the user judges agreement. Solver tolerances and incomplete-data checks remain execution controls.

### 1.1 Papers and progression

- **Part 1:** Hirschhorn (2019) supplies the radial fuel model. Hirschhorn (2020) supplies the preceding isothermal beta/gamma diffusion couple. Quaini (2018), Li (2010), Kim (2014), Galloway (2015) and Mohanty (2011) supply thermodynamic, kinetic and thermal inputs.
- **Part 2:** Jung (2025) supplies the porosity/sodium conductivity model and its parameter studies.
- **Part 3:** Wen (2022) supplies a vacancy-based chemical-mobility enhancement to examine on the common fuel model.

Each author/year label names a paper listed with its **full title and local PDF link** in [References and files](#7-references-and-files) below. Figure, table and equation numbers following a paper name refer to that paper. Internal references explicitly name a section of **this Plan** or a numbered **Step**. A later step normally starts from its specified fresh initial state; reusing a model does not mean restarting from an irradiated solution.

### 1.2 Step sequence

| Step | Model change | Paper data |
| --- | --- | --- |
| 1.1 | Free-energy materials | Quaini (2018), SGTE/PURE5 coefficients |
| 1.2 | Gamma tracer diffusion and mobility | Li (2010), Table 2 and complete Fig. 2 |
| 1.3 | Isothermal gamma diffusion couple | Li (2010), Fig. 5b |
| 1.4 | Isothermal beta/gamma KKS couple | Hirschhorn (2020), Figs. 2, 7 and Table 1 |
| 1.5 | Simplified radial KKS, prescribed temperature | Hirschhorn (2019), Fig. 3 |
| 1.6 | Thermal migration | Hirschhorn (2019), Fig. 3 |
| 1.7 | Coupled heat conduction | Hirschhorn (2019), Fig. 3; Fig. 6 as optimized-source context |
| 1.8 | Published optimized modifiers, DP-81 | Hirschhorn (2019), Figs. 4, 6, 7 and Table 2 |
| 1.9 | DP-11 and numerical sensitivity study | Hirschhorn (2019), Fig. 5 |
| 2.1 | Jung heat source with prescribed conductivity | Jung (2025), Fig. 5b–c |
| 2.2 | Unporous conductivity correlation | Jung (2025), Fig. 5, zero-porosity case |
| 2.3 | Porosity-dependent conductivity | Jung (2025), Fig. 5 |
| 2.4 | Sodium infiltration | Jung (2025), Figs. 3b and 6 |
| 2.5 | Jung DP-11 conditions | Jung (2025), Fig. 4 |
| 3.1 | Irradiation enhancement, DP-81 | Wen (2022), Fig. 3; DP-81 references from Step 2.4 |
| 3.2 | Irradiation enhancement, DP-11 | DP-11 references from Step 2.5 |

### 1.3 Common reporting and workflow

Identify every input as a published parameter, a value derived from source data, or a project assumption. Retain published values and explicitly document any interpretation of an inconsistent equation. Do not adjust time, coefficients or reference extraction to satisfy a comparison threshold.

Store original source artwork, extracted coordinates, units, calibration and exclusions in each step’s `reference/` directory. Extract references independently of the calculated profiles. Compare whole curves over their common domain, without inventing endpoints. Distinguish prediction curves, experimental symbols, graphical reading uncertainty and numerical error.

Each ReadMe should present the requested observables, figures, differences and limitations, as well as mass conservation, field ranges, weak KKS residuals, final-time checks and relevant refinement studies. A publication discrepancy is not an execution failure. Separate extraction, preparation, execution, analysis and plotting as described in [Directory layout](#25-directory-layout) and [AGENTS.md](../AGENTS.md).

## 2. Common framework

### 2.1 Governing equations and sign convention

The conserved variable is the Zr atom fraction $c$; from Step 1.4 on, the γ order parameter $\phi$ and the KKS phase concentrations are added; from Step 1.7 on, the temperature is an unknown.

$$

\frac{\partial c}{\partial t}=\nabla\cdot\left(M_c\nabla w\right)-\nabla\cdot\left(M_T\frac{\nabla T}{T}\right),
\qquad
w=\frac{\delta F}{\delta c},
\qquad
\frac{\partial\phi}{\partial t}=-L\frac{\delta F}{\delta\phi},
\qquad
0=\nabla\cdot\left(k\nabla T\right)+\dot q .

$$

PALM's convention is the flux $\mathbf J=-M_c\nabla w+M_T\nabla T/T$: a positive $M_T$ moves Zr toward the hot side. Use quasi-steady heat conduction as an explicit separation-of-timescales assumption; the adopted model does not require unspecified density and heat-capacity inputs.

Use the following explicit mapping between the paper expressions and PALM’s thermal-flux convention. Examine its consequences in Steps 1.6–1.8; do not treat the mapping as a uniquely established reconstruction of the source implementation:

| Source | Printed | Adopted convention | `M_T` in PALM |
| --- | --- | --- | --- |
| Mohanty (2011), Eqs. (1), (3) | $J_T=+M_Q\nabla T/T$ with $M_Q=c(1-c)[\beta_U\widetilde Q_U^*-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^*]$ | consistent | γ phase: this expression |
| Hirschhorn (2019) Eq. (1); Jung (2025) Eq. (1) | $-M_T\nabla T/T$ inside the divergence, which reads as $M_T>0$ → hot side | standard convention, positive heat of transport → cold side (see this Plan’s [Part 1 source interpretations](#33-part-1-source-interpretations)) | α, β: the printed $M_T^i$ with a minus sign; γ: Mohanty's expression |
| Wen (2022) Eq. (4) | same as Hirschhorn | not needed: Part 3 takes only $\xi$ from Wen | — |

### 2.2 MOOSE objects

Variable `w` carries the mass balance and variable `c` carries the definition of `w`, as in the standard MOOSE split form.

| Term | Step 1.3 (single phase) | Steps 1.4 onward (KKS) |
| --- | --- | --- |
| $\partial c/\partial t$ | `ADCoupledTimeDerivative` (`variable = w`, `v = c`) | same |
| $\nabla\cdot(M_c\nabla w)$ | `ADSplitCHWRes` | same |
| $-\nabla\cdot(M_T\nabla T/T)$ | — | `ADThermalMigration` (from Step 1.6) |
| $w=\delta F/\delta c$ | `ADSplitCHParsed` with $\kappa_c=0$ | `KKSSplitCHCRes`, `KKSPhaseConcentration`, `KKSPhaseChemicalPotential` |
| $\phi$ equation | — | `TimeDerivative`, `KKSACBulkF`, `KKSACBulkC`, `ACInterface` |
| Temperature | uniform constant | uniform constant (1.4); AuxVariable (1.5–1.6); from 1.7: `ADHeatConduction`, `ADMatHeatSource`, `DirichletBC` at $r_0$ |

The KKS kernels are not AD, so the phase free energies, $h(\phi)$, $g(\phi)$ and $L$ are `DerivativeParsedMaterial` objects, with `T` added to their `coupled_variables` once temperature is a variable. `M_c`, `M_T`, `k` and $\dot q$ are `ADParsedMaterial` objects of $(c,\phi,c_{\alpha\beta},c_\gamma,T)$ that write $h(\phi)$ and $h_{\alpha\beta}(T)$ inline, which avoids a name clash between AD and non-AD properties. Burnup-dependent factors enter as AuxVariables set by `FunctionAux`. Solver: monolithic `NEWTON` with LU (the problems are 1-D), `IterationAdaptiveDT`.

In Step 1.3, use `ADDerivativeParsedMaterial` for the original γ free energy: `ADSplitCHParsed` requires its AD composition derivative. This changes the material type from the Step 1.1 inspection input, without changing the energy expression.

In Step 1.4, use MUMPS for the LU factorization (`-pc_factor_mat_solver_type mumps`). Its pivoting handles the zero diagonal blocks introduced by the KKS constraints. MUMPS is already available in the existing PALM/PETSc build.

### 2.3 Why `ADThermalMigration` replaces `SoretDiffusion`

MOOSE's `SoretDiffusion` discretizes $\int_\Omega D\,Q\,c/(k_BT^2)\,\nabla T\cdot\nabla\psi\,\mathrm dV$ with $k_B$ hard-coded in eV/K. Expressing the papers' flux $M_T\nabla T/T$ with it needs $D=M_ck_BT/c$ and $Q=-M_T/M_c$. That mapping has three problems that grow in the multiphase model:

1. Incomplete Jacobian. The kernel differentiates only its explicit dependence on $c$ and $T$, not the derivatives of $D$ and $Q$. Here $M_T$ depends on $\phi$, $c_{\alpha\beta}$, $c_\gamma$ and $T$, and those Jacobian blocks would be missing entirely.
2. Fixed units. A hard-coded $k_B$ in eV/K forces eV-based units, while all three parts use J/mol and J/m³.
3. Artificial singularity. Splitting $M_T$ into $D\,Q\,c$ puts $1/c$ into $D$, which is singular as $c\to0$, a limit the Zr-depleted β-rich bathtub ($c\approx0.01$) actually reaches.

`ADThermalMigration` (in `include/kernels/` and `src/kernels/`) discretizes

$$

R_{\mathrm{TM}}=-\int_\Omega\frac{M_T}{T}\,\nabla T\cdot\nabla\psi\,\mathrm dV .

$$

It reads $M_T$ directly as an AD material property, accepts either sign (negative for α and β here), contains no physical constants, and obtains the full Jacobian through automatic differentiation. Its tests in `test/tests/kernels/ad_thermal_migration/` cover an exact steady state, a reversed gradient, a `PetscJacobianTester` run and equivalence with `SoretDiffusion`. MOOSE's own `ADCHSoretMobility` has the same weak form with the opposite sign; the PALM kernel is kept because its sign matches the convention of this Plan’s [Governing equations and sign convention](#21-governing-equations-and-sign-convention).

### 2.4 Units and conversions

| Quantity                                                                                    | Unit in PALM             | Note                                                                                     |
| ------------------------------------------------------------------------------------------- | ------------------------ | ---------------------------------------------------------------------------------------- |
| Length, time, temperature                                                                   | m, s, K                  | °C + 273.15                                                                              |
| Molar free energy $f_{\mathrm m}$, heats of transport $\widetilde Q^*$, activation energies | J/mol                    | the code uses $f=f_{\mathrm m}/V_m$ in J/m³                                              |
| Molar volume $V_m$                                                                          | m³/mol                   | $1.249\times10^{-5}$ (Hirschhorn (2019), Jung (2025)); $1.309\times10^{-5}$ (Hirschhorn (2020))     |
| Atomic mobility $\beta_i$                                                                   | m² mol/(J s)             | Li (2010): $\beta_i=\exp(Q_i/RT)/(RT)$, tracer $D_i^*=RT\beta_i$                           |
| $M_c$, $M_T$, $L$                                                                           | m⁵/(J s), m²/s, m³/(J s) | —                                                                                        |
| Conductivity, power density                                                                 | W/(m K), W/m³            | —                                                                                        |
| Burnup $B$                                                                                  | fraction                 | 3.6 at.% is written 0.036                                                                |
| Mohanty's per-atom heats                                                                    | → J/mol                  | $+2.5\times10^{-20}$ J = +15.06 kJ/mol (U); $-17.5\times10^{-20}$ J = −105.4 kJ/mol (Zr) |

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
│   └── README.md                Part 1 reports and script usage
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

Step 1.4 onward uses this structure:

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

No Python program, shell script or compatibility wrapper belongs in a step
root. The responsibilities remain separate: extraction does not run the solver,
execution does not analyze or plot, and plotting reads saved data without
rerunning the other operations. A preparation module may be called by the
execution script. The final section of each affected `ReadMe.md` documents every
program, helper module and test, its inputs/outputs and exact commands from the
step directory, including environment and optional flags. See the project-wide
[AGENTS.md](../AGENTS.md).

Steps 1.1–1.3 keep their existing layout because this revision excludes them.
The central `data/` and `scripts/` directories remain unused placeholders.
Directories for subsequent steps and part summaries in the diagram are planned.
Existing archived cases are preserved. No C++ beyond `ADThermalMigration` is
planned; MOOSE sources are not modified.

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
- Existing checks: the five states $(c,T)=(0.22,1100)$, $(0.44,974)$, $(0,1100)$, $(1,1100)$ and $(0.13,1223)$ give 30 passing MOOSE–Python comparisons. The independently extracted Fig. 2a,c readings at 1100 K are $D_U^*=6.489665\times10^{-13}$ and $D_{\mathrm{Zr}}^*=9.486492\times10^{-15}\,\mathrm{m^2/s}$ and pass the existing 0.1-decade tolerance. Retain these as regression checks. The additional work below is required before declaring the expanded Step 1.2 validation complete.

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
4. **Report curve and experimental comparisons separately.** At each source-curve sample use the error in decades defined below, retain the existing 0.1-decade acceptance limit, and report the maximum and RMS error for every panel along with domain coverage. Estimate each panel's extraction uncertainty independently; the existing 0.02-decade estimate applies only to the earlier 2a,c readings until checked for the new extraction. Do not silently omit failed samples or widen the tolerance. For experimental symbols, report residuals and data counts by literature series, separately from the black-curve reproduction errors. The assessment was fitted to those measurements, so this is a reproduction of the published assessment, not independent experimental validation; graphical reading uncertainty is not an experimental error bar.

$$

\Delta_j=\log_{10}\!\left[\frac{D_{\mathrm{calc}}^*(T_j)}{D_{\mathrm{Li\ curve}}^*(T_j)}\right],\qquad
E_{\max}=\max_j\lvert\Delta_j\rvert,\qquad
E_{\mathrm{RMS}}=\sqrt{\frac{1}{N}\sum_{j=1}^{N}\Delta_j^2},\qquad
E_{\max}\le0.1.

$$

**Required outputs and completion.** Store the extracted curves in `reference/li_fig2_curves.csv`, the experimental readings in `reference/li_fig2_experiments.csv`, and calibration, uncertainty and exclusions in an accompanying methods file. Save `results/li_fig2_reproduction.png` and `.pdf`, the temperature sweep in `results/diffusion_temperature_sweep.csv`, pointwise errors in `results/li_fig2_curve_comparison.csv`, and per-panel/experimental-series summaries in JSON. Update `run.py` to generate these outputs and return failure for an unmet curve or material criterion; the ReadMe must show the complete figure, source chain, numerical errors and limitations. These filenames describe required new artifacts; they do not imply that the current scripts already produce them. Completion requires all three panels, their full visible curve coverage and all material/curve checks, not only the original two passing values.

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

### 4.1 Jung conductivity, porosity and sodium formulas

Use Jung (2025) for the conductivity, porosity, sodium and uniform heat-source expressions below. Retain Part 1 thermodynamics, interface parameters and published kinetic modifiers unless a step table explicitly changes them.

$$

k=P_c\,(1-P)^{1.5}\,k_0(T,c),
\qquad
k_0=a_1+a_2T+a_3T^2,
\qquad
a_1=17.5\,\frac{1-2.23W_{\mathrm{Zr}}}{1+1.61W_{\mathrm{Zr}}},
\qquad
a_2=1.54\times10^{-2}\,\frac{1+0.061W_{\mathrm{Zr}}}{1+1.61W_{\mathrm{Zr}}},
\qquad
a_3=9.38\times10^{-6}

$$

$$

P_c=1-\frac{3P_{\mathrm{Na}}}{1-P}\cdot\frac{1-k_{\mathrm{Na}}/k_0}{1.163+1.837\,k_{\mathrm{Na}}/k_0},
\qquad
k_{\mathrm{Na}}=93-0.0581\,\theta+1.173\times10^{-5}\theta^2,
\quad
\theta=T-273.15

$$

$$

P=s_P(B)\left[0.4\,\phi+0.13\,(1-\phi)\right],
\qquad
s_P=\min\left(\frac{B}{0.01},1\right),
\qquad
P_{\mathrm{Na}}=P_{\mathrm{Na}}^{\mathrm{target}}\min\left(\max\left(\frac{B-0.01}{0.005},0\right),1\right),
\qquad
\dot q=\frac{\mathrm{LHGR}\,(1-B)}{\pi r_0^2}

$$


Here $P$ is porosity, $P_{\mathrm{Na}}$ is sodium infiltration fraction, $P_c$ is its conductivity correction, $k_0$ is unporous alloy conductivity, and $k_{\mathrm{Na}}$ is sodium conductivity. The coefficients $a_1$, $a_2$, $a_3$ multiply the constant, linear and quadratic temperature terms, respectively, to give conductivity in W/(m K). Use atom-to-mass-fraction conversion from [Part 1 model formulas](#31-part-1-model-formulas).

### 4.2 Jung source interpretations

| Input or equation | Source issue | Planned treatment |
| --- | --- | --- |
| Thermodynamic and phase functions | Jung (2025) inherits Hirschhorn’s model but prints an inconsistent barrier and unary functions | Retain the double well and directly sourced unary energies from Part 1. |
| Composition conversion | Jung (2025), Eqs. 34–35 are circular as printed | Use standard atomic-to-mass-fraction conversion; do not refit the conductivity. |
| Sodium correction | Jung (2025), Eq. 31 requires careful reading of the denominator | Use $3P_{\mathrm{Na}}/(1-P)$ and disclose this interpretation. |
| Heat equation and geometry | Jung (2025) states one dimension and gives a transient heat equation without all transient thermal parameters | Use 1D RZ and quasi-steady heat balance; isolate these choices in Step 2.1. |
| Initial state and time | Jung (2025), Fig. 3a provides a DP-81 initial profile but no complete simulation duration | State fresh initial fields, heat-solver guess and assumed duration in every step; do not restart from Part 1’s final composition. |
| Porosity-only comparison | Jung (2025)’s parameter study retains baseline sodium | Steps 2.2–2.3 omit sodium deliberately to separate effects; identify this when comparing figures. |

### 4.3 Steps


#### Step 2.1: Jung heat source with prescribed conductivity

##### 1. New physical mechanisms or factors

Introduce Jung’s spatially uniform, burnup-reduced heat source. Isolate steady radial conduction with source-derived conductivity; do not evolve composition or phase.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D RZ; 2170 µm | [Jung (2025)](paper_Jung_2025); explicit radial interpretation |
| Calculation time | Stationary solve at final burnup; no irradiation-time integration | Project isolation of heat model |
| Final burnup, $B$ | 0.036 | [Jung (2025)](paper_Jung_2025), DP-81 |
| Surface temperature, $T_s$ | 900 K; center symmetry | [Jung (2025)](paper_Jung_2025) |
| Initial temperature guess | Linear from 990 K at center to 900 K at surface | [Jung (2025)](paper_Jung_2025); starting guess only |
| Mesh | 1000 linear elements with separate refinement | Project numerical choice; not a fitted physical parameter |

##### 3. Parameters and sources

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Linear heat generation rate, $\mathrm{LHGR}$ | 24000 W/m | [Jung (2025)](paper_Jung_2025) |
| Prescribed radial conductivity, $k(r)$ | Digitized $P=0$ and Baseline curves from Fig. 5c, in W/(m K) | [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$ | [Jung (2025)](paper_Jung_2025) |

##### 4. Paper data to reproduce

[Jung (2025)](paper_Jung_2025): reproduce both full temperature profiles in **Fig. 5b** using their conductivity curves from **Fig. 5c**. This isolates source/geometry interpretation from the conductivity correlation.

##### 5. Other points requiring attention

Store conductivity pixels, interpolation method and units. Check integrated radial source and surface heat flow. RZ geometry and quasi-steady conduction are explicit project interpretations.

#### Step 2.2: Jung conductivity without porosity or sodium

##### 1. New physical mechanisms or factors

Restore coupled redistribution and replace Kim’s conductivity times the burnup multiplier by Jung’s unporous conductivity. Adopt Jung’s initial composition and uniform heat source. Set porosity and sodium infiltration to zero.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Jung (2025)](paper_Jung_2025); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.23 | [Jung (2025)](paper_Jung_2025) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Jung (2025)](paper_Jung_2025); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter; starting proposal for this planned step |
| Surface temperature, $T_s$ | 900 K | [Jung (2025)](paper_Jung_2025) |
| Linear heat rate, $\mathrm{LHGR}$ | 24000 W/m | [Jung (2025)](paper_Jung_2025) |
| Final burnup, $B_{\mathrm{end}}$ | 0.036 | [Jung (2025)](paper_Jung_2025) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Jung (2025)](paper_Jung_2025) |
| Initial temperature and phase state | Initial phase field $\phi(r)=0.5-0.1r/r_0$; solve KKS partition at initial composition. Start the heat solve from a linear guess with center 90 K above the surface | [Jung (2025)](paper_Jung_2025), Fig. 3a; KKS partition and compatible heat solve are project choices |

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
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722; enters beta chemical and thermal mobilities | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981; shared scaling in the main interpretation | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma chemical-mobility modifier; see [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma thermal-mobility modifier |
| Unporous U–Zr conductivity, $k_0(T,W_{\mathrm{Zr}})$ | Quadratic temperature correlation; coefficients in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas) | [Jung (2025)](paper_Jung_2025) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; standard atom-to-mass-fraction conversion | Inherited Step 1.7 constants; composition-conversion interpretation for [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q(B)$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$; no composition multiplier | [Jung (2025)](paper_Jung_2025) |
| Porosity, $P$; sodium infiltration fraction, $P_{\mathrm{Na}}$ | Both 0 | Project isolated-conductivity case |

##### 4. Paper data to reproduce

[Jung (2025)](paper_Jung_2025): compare complete composition, temperature, conductivity and phase profiles of the **$P=0$ case in Fig. 5**. Identify that this no-sodium calculation differs from the paper’s case, which retains baseline sodium.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Use standard atom-to-mass-fraction conversion rather than Jung’s circular printed definitions. Retain inherited energy and thermal-sign interpretations; do not adjust conductivity coefficients to align curves.

Jung does not report simulation time. Retain the 284 EFPD assumption, and carry any separately investigated duration consistently into the subsequent porosity/sodium comparisons. Solve the initial local KKS constraints using the prescribed phase field. The temperature initialization is only a heat-solver guess. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 2.3: Porosity-dependent conductivity

##### 1. New physical mechanisms or factors

Multiply conductivity by the porosity factor. Run constant-porosity cases, then phase-dependent porosity growing with burnup. Keep sodium infiltration zero.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Jung (2025)](paper_Jung_2025); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.23 | [Jung (2025)](paper_Jung_2025) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Jung (2025)](paper_Jung_2025); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter; starting proposal for this planned step |
| Surface temperature, $T_s$ | 900 K | [Jung (2025)](paper_Jung_2025) |
| Linear heat rate, $\mathrm{LHGR}$ | 24000 W/m | [Jung (2025)](paper_Jung_2025) |
| Final burnup, $B_{\mathrm{end}}$ | 0.036 | [Jung (2025)](paper_Jung_2025) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Jung (2025)](paper_Jung_2025) |
| Initial temperature and phase state | Initial phase field $\phi(r)=0.5-0.1r/r_0$; solve KKS partition at initial composition. Start the heat solve from a linear guess with center 90 K above the surface | [Jung (2025)](paper_Jung_2025), Fig. 3a; KKS partition and compatible heat solve are project choices |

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
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722; enters beta chemical and thermal mobilities | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981; shared scaling in the main interpretation | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma chemical-mobility modifier; see [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma thermal-mobility modifier |
| Unporous U–Zr conductivity, $k_0(T,W_{\mathrm{Zr}})$ | Quadratic temperature correlation; coefficients in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas) | [Jung (2025)](paper_Jung_2025) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; standard atom-to-mass-fraction conversion | Inherited Step 1.7 constants; composition-conversion interpretation for [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q(B)$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$; no composition multiplier | [Jung (2025)](paper_Jung_2025) |
| Constant porosity cases, $P$ | 0.10, 0.20 and 0.30 from the start of each constant-porosity run | [Jung (2025)](paper_Jung_2025) |
| Gamma and non-gamma limiting porosities, $P_\gamma$, $P_{\alpha\beta}$ | 0.40 and 0.13 | [Jung (2025)](paper_Jung_2025) |
| Porosity growth factor, $s_P(B)$; saturation burnup, $B_P$ | $s_P=\min(B/B_P,1)$; $B_P=0.01$ | [Jung (2025)](paper_Jung_2025) |
| Porosity conductivity exponent, $n_P$ | 1.5 in $(1-P)^{n_P}$ | [Jung (2025)](paper_Jung_2025) |
| Sodium infiltration fraction, $P_{\mathrm{Na}}$ | 0 | Project separation of porosity and sodium effects |

##### 4. Paper data to reproduce

[Jung (2025)](paper_Jung_2025): reproduce the profile families in **Fig. 5** for constant porosities 0.10, 0.20 and 0.30 and the phase-dependent case. Identify that this phase-dependent case omits baseline sodium until Step 2.4.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Constant-porosity cases use their assigned porosity from the start. Only phase-dependent porosity uses the burnup ramp. Land exactly at porosity saturation.

Report absolute profiles and center temperature rises relative to the $P=0$ calculation; identify the reference when using ratios. Porosity range and positive conductivity are model-domain checks. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 2.4: Sodium infiltration and the full Jung Baseline

##### 1. New physical mechanisms or factors

Add sodium’s conductivity contribution to phase-dependent porosity. Compare the baseline sodium fraction with two larger infiltration levels.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Jung (2025)](paper_Jung_2025); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.23 | [Jung (2025)](paper_Jung_2025) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Jung (2025)](paper_Jung_2025); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter; starting proposal for this planned step |
| Surface temperature, $T_s$ | 900 K | [Jung (2025)](paper_Jung_2025) |
| Linear heat rate, $\mathrm{LHGR}$ | 24000 W/m | [Jung (2025)](paper_Jung_2025) |
| Final burnup, $B_{\mathrm{end}}$ | 0.036 | [Jung (2025)](paper_Jung_2025) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Jung (2025)](paper_Jung_2025) |
| Initial temperature and phase state | Initial phase field $\phi(r)=0.5-0.1r/r_0$; solve KKS partition at initial composition. Start the heat solve from a linear guess with center 90 K above the surface | [Jung (2025)](paper_Jung_2025), Fig. 3a; KKS partition and compatible heat solve are project choices |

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
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722; enters beta chemical and thermal mobilities | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981; shared scaling in the main interpretation | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma chemical-mobility modifier; see [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma thermal-mobility modifier |
| Unporous U–Zr conductivity, $k_0(T,W_{\mathrm{Zr}})$ | Quadratic temperature correlation; coefficients in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas) | [Jung (2025)](paper_Jung_2025) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; standard atom-to-mass-fraction conversion | Inherited Step 1.7 constants; composition-conversion interpretation for [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q(B)$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$; no composition multiplier | [Jung (2025)](paper_Jung_2025) |
| Gamma and non-gamma limiting porosities, $P_\gamma$, $P_{\alpha\beta}$ | 0.40 and 0.13 | [Jung (2025)](paper_Jung_2025) |
| Porosity growth factor, $s_P(B)$; saturation burnup, $B_P$ | $s_P=\min(B/B_P,1)$; $B_P=0.01$ | [Jung (2025)](paper_Jung_2025) |
| Porosity conductivity exponent, $n_P$ | 1.5 in $(1-P)^{n_P}$ | [Jung (2025)](paper_Jung_2025) |
| Target sodium infiltration fraction, $P_{\mathrm{Na}}^{\mathrm{target}}$ | 0.05 for Baseline; 0.25 and 0.50 for the parameter study | [Jung (2025)](paper_Jung_2025) |
| Sodium infiltration start and end burnups, $B_{\mathrm{Na},0}$, $B_{\mathrm{Na},1}$ | 0.010 and 0.015; linear ramp between them | [Jung (2025)](paper_Jung_2025) |
| Sodium conductivity, $k_{\mathrm{Na}}(T)$; infiltration correction, $P_c$ | Expressions in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas); Celsius only in the sodium polynomial | [Jung (2025)](paper_Jung_2025) |

##### 4. Paper data to reproduce

[Jung (2025)](paper_Jung_2025): reproduce all cases in **Fig. 6** and Baseline profiles in **Fig. 3b**. Compare DP-81 PIE symbols separately from predictions. Identify measurements through Jung’s cited experimental source; the graph is not an original measurement file.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Use the factor $3P_{\mathrm{Na}}/(1-P)$ and document this reading of Jung (2025), Eq. 31. Sodium levels are fractions; use Celsius only in the sodium-conductivity polynomial. Land exactly at both infiltration-ramp endpoints.

Check zero sodium against Step 2.3’s phase-dependent model. Plot all sodium cases together and report profiles, zone positions, conductivity and temperature-rise ratios with their reference. Preserve near-surface features without adjusting unrelated physics. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 2.5: Jung DP-11 case and Part 2 closure

##### 1. New physical mechanisms or factors

Apply the full porosity/sodium model to DP-11. Use the baseline sodium level without a new fit.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Jung (2025)](paper_Jung_2025); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.23 | [Jung (2025)](paper_Jung_2025) |
| Duration, $t_{\mathrm{end}}$ | Approximately 583 EFPD, scaled from DP-81 by burnup and linear power | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Jung (2025)](paper_Jung_2025); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter; starting proposal for this planned step |
| Surface temperature, $T_s$ | 910 K | [Jung (2025)](paper_Jung_2025) |
| Linear heat rate, $\mathrm{LHGR}$ | 25000 W/m | [Jung (2025)](paper_Jung_2025) |
| Final burnup, $B_{\mathrm{end}}$ | 0.077 | [Jung (2025)](paper_Jung_2025) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Jung (2025)](paper_Jung_2025) |
| Initial temperature and phase state | Initial phase field $\phi(r)=0.5-0.1r/r_0$; solve KKS partition at initial composition. Start the heat solve from a linear guess with center 90 K above the surface | [Jung (2025)](paper_Jung_2025), Fig. 3a; KKS partition and compatible heat solve are project choices |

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
| Beta diffusivity multiplier, $s_{D,\beta}$ | 2.722; enters beta chemical and thermal mobilities | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma atomic-mobility multiplier, $s_\gamma$ | 9.981; shared scaling in the main interpretation | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma chemical-mobility modifier; see [Part 1 source interpretations](#33-part-1-source-interpretations) |
| Beta heat-of-transport multiplier, $s_{Q,\beta}$ | 0.617 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |
| Gamma thermal-term multiplier, $s_{Q,\gamma}$ | 1.395 | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 labels this a gamma thermal-mobility modifier |
| Unporous U–Zr conductivity, $k_0(T,W_{\mathrm{Zr}})$ | Quadratic temperature correlation; coefficients in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas) | [Jung (2025)](paper_Jung_2025) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; standard atom-to-mass-fraction conversion | Inherited Step 1.7 constants; composition-conversion interpretation for [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q(B)$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$; no composition multiplier | [Jung (2025)](paper_Jung_2025) |
| Gamma and non-gamma limiting porosities, $P_\gamma$, $P_{\alpha\beta}$ | 0.40 and 0.13 | [Jung (2025)](paper_Jung_2025) |
| Porosity growth factor, $s_P(B)$; saturation burnup, $B_P$ | $s_P=\min(B/B_P,1)$; $B_P=0.01$ | [Jung (2025)](paper_Jung_2025) |
| Porosity conductivity exponent, $n_P$ | 1.5 in $(1-P)^{n_P}$ | [Jung (2025)](paper_Jung_2025) |
| Target sodium infiltration fraction, $P_{\mathrm{Na}}^{\mathrm{target}}$ | 0.05 | [Jung (2025)](paper_Jung_2025), Baseline |
| Sodium infiltration start and end burnups, $B_{\mathrm{Na},0}$, $B_{\mathrm{Na},1}$ | 0.010 and 0.015; linear ramp between them | [Jung (2025)](paper_Jung_2025) |
| Sodium conductivity, $k_{\mathrm{Na}}(T)$; infiltration correction, $P_c$ | Expressions in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas); Celsius only in the sodium polynomial | [Jung (2025)](paper_Jung_2025) |

##### 4. Paper data to reproduce

[Jung (2025)](paper_Jung_2025): reproduce complete DP-11 profiles and PIE comparisons in **Fig. 4**. Use the same composition, phase-zone and near-surface definitions as DP-81.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Jung does not specify a separate DP-11 initial phase/composition state. Retain the DP-81 prescription as an assumption and adapt the heat guess to the DP-11 boundary temperature. Scale duration by the same burnup-per-unit-power rule as Step 1.9.

Repeat a mesh/time study of the DP-81 Baseline and document both pin comparisons in the Part 2 ReadMe. Keep assumed duration, digitization and modifier interpretations visible.

## 5. Part 3: Irradiation-enhanced chemical diffusion

### 5.1 Wen enhancement formula

Use the vacancy-enhancement law from Wen (2022), Eqs. 21, 23 and 24:

$$

M_c^{I}=\xi(T)\,M_c,
\qquad
\xi(T)=1+\frac{C_v^r}{C_v^e(T)},
\qquad
C_v^e=A_v\exp\left(-\frac{E_v^f}{k_BT}\right),
\qquad
E_v^f=1.20\ \mathrm{eV},\quad A_v=1,\quad C_v^r=7.04\times10^{-7}.

$$


The per-step tables identify vacancy formation energy, equilibrium prefactor, irradiation-vacancy concentration and Boltzmann constant. The baseline chemical mobility in this expression has its fitted diffusivity/atomic-mobility enhancements set to one.

### 5.2 Wen source interpretations

| Model choice | Source and limitation | Planned treatment |
| --- | --- | --- |
| Enhancement acts on chemical mobility | Wen (2022), Eq. 24 | Multiply chemical mobility only; do not add the factor to thermal mobility. |
| Constant irradiation-vacancy concentration | Wen (2022) evaluates it at different reference power/temperature conditions | Retain the printed value and state this limitation for both pins. |
| Other Wen model ingredients | Wen (2022) uses other kinetic choices and a short numerical duration | Do not adopt them silently. Study the enhancement law on the stated common model and identify the comparison as such. |

### 5.3 Steps


#### Step 3.1: Irradiation-enhanced diffusion for DP-81

##### 1. New physical mechanisms or factors

Starting from the full Jung Baseline, replace fitted beta diffusivity and gamma atomic-mobility enhancements by Wen’s temperature-dependent vacancy enhancement of chemical mobility. Retain beta heat and gamma thermal-term multipliers.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Jung (2025)](paper_Jung_2025); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.23 | [Jung (2025)](paper_Jung_2025) |
| Duration, $t_{\mathrm{end}}$ | 284 EFPD = 24537600 s | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Jung (2025)](paper_Jung_2025); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter; starting proposal for this planned step |
| Surface temperature, $T_s$ | 900 K | [Jung (2025)](paper_Jung_2025) |
| Linear heat rate, $\mathrm{LHGR}$ | 24000 W/m | [Jung (2025)](paper_Jung_2025) |
| Final burnup, $B_{\mathrm{end}}$ | 0.036 | [Jung (2025)](paper_Jung_2025) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Jung (2025)](paper_Jung_2025) |
| Initial temperature and phase state | Initial phase field $\phi(r)=0.5-0.1r/r_0$; solve KKS partition at initial composition. Start the heat solve from a linear guess with center 90 K above the surface | [Jung (2025)](paper_Jung_2025), Fig. 3a; KKS partition and compatible heat solve are project choices |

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
| Unporous U–Zr conductivity, $k_0(T,W_{\mathrm{Zr}})$ | Quadratic temperature correlation; coefficients in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas) | [Jung (2025)](paper_Jung_2025) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; standard atom-to-mass-fraction conversion | Inherited Step 1.7 constants; composition-conversion interpretation for [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q(B)$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$; no composition multiplier | [Jung (2025)](paper_Jung_2025) |
| Gamma and non-gamma limiting porosities, $P_\gamma$, $P_{\alpha\beta}$ | 0.40 and 0.13 | [Jung (2025)](paper_Jung_2025) |
| Porosity growth factor, $s_P(B)$; saturation burnup, $B_P$ | $s_P=\min(B/B_P,1)$; $B_P=0.01$ | [Jung (2025)](paper_Jung_2025) |
| Porosity conductivity exponent, $n_P$ | 1.5 in $(1-P)^{n_P}$ | [Jung (2025)](paper_Jung_2025) |
| Target sodium infiltration fraction, $P_{\mathrm{Na}}^{\mathrm{target}}$ | 0.05 | [Jung (2025)](paper_Jung_2025), Baseline |
| Sodium infiltration start and end burnups, $B_{\mathrm{Na},0}$, $B_{\mathrm{Na},1}$ | 0.010 and 0.015; linear ramp between them | [Jung (2025)](paper_Jung_2025) |
| Sodium conductivity, $k_{\mathrm{Na}}(T)$; infiltration correction, $P_c$ | Expressions in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas); Celsius only in the sodium polynomial | [Jung (2025)](paper_Jung_2025) |
| Vacancy formation energy, $E_v^f$ | 1.20 eV | [Wen (2022)](paper_Wen_2022) |
| Equilibrium vacancy prefactor, $A_v$ | 1 | [Wen (2022)](paper_Wen_2022) |
| Irradiation-induced vacancy concentration, $C_v^r$ | $7.04\times10^{-7}$, constant | [Wen (2022)](paper_Wen_2022) |
| Boltzmann constant, $k_B$ | $8.617333262145\times10^{-5}\,\mathrm{eV/K}$ | Universal constant; eV units match vacancy formation energy |
| Chemical-mobility enhancement factor, $\xi(T)$ | $1+C_v^r/[A_v\exp(-E_v^f/(k_BT))]$ | [Wen (2022)](paper_Wen_2022) |
| Beta diffusivity and gamma atomic-mobility multipliers, $s_{D,\beta}$, $s_\gamma$ | Both 1 before applying the chemical enhancement | Project comparison of irradiation and fitted enhancements |
| Beta heat and gamma thermal-term multipliers, $s_{Q,\beta}$, $s_{Q,\gamma}$ | 0.617 and 1.395, retained | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |

##### 4. Paper data to reproduce

[Wen (2022)](paper_Wen_2022): compare with irradiation-enhanced composition and phase profiles in **Fig. 3**. Also compare with DP-81 PIE and the full Jung Baseline from Step 2.4. These are comparisons of explicitly different setups, not an exact reproduction of Wen’s complete numerical experiment.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Apply $\xi$ to chemical mobility only, following Wen (2022), Eq. 24. Removing shared gamma atomic-mobility scaling also removes its contribution to gamma thermal mobility; do not silently leave 9.981 there. The separate thermal-term factor 1.395 remains.

Retain Wen’s constant irradiation-induced vacancy concentration despite its different reference power. Do not introduce a defect-rate PDE, an unspecified gamma prefactor or Wen’s other model changes. Include a zero-irradiation-vacancy control, use identical curve-error domains and normalization, and state every reference duration. Use Newton/MUMPS. Record conservation, field ranges, weak KKS residuals, completed final time and mesh/time sensitivity in the ReadMe. Solver controls do not define paper agreement. Use 2000 elements, an initial 5 s step and a maximum 50000 s step for paired refinement.

#### Step 3.2: Irradiation-enhanced diffusion for DP-11

##### 1. New physical mechanisms or factors

Change to DP-11 conditions while retaining the same vacancy-enhancement model and other material assumptions.

##### 2. Model setup

| Physical quantity / parameter | Value or definition | Source |
| --- | --- | --- |
| Geometry and fuel radius, $r_0$ | 1D axisymmetric radial (RZ); 2170 µm | [Jung (2025)](paper_Jung_2025); RZ interpretation retained |
| Initial Zr atom fraction, $c_0$ | 0.23 | [Jung (2025)](paper_Jung_2025) |
| Duration, $t_{\mathrm{end}}$ | Approximately 583 EFPD, scaled from DP-81 by burnup and linear power | Project duration assumption; DP-81 irradiation time from Hofman (1996), quoted in [Jung (2025)](paper_Jung_2025) |
| Solute and phase boundaries | Natural zero total solute flux and zero normal phase gradient at both ends | [Jung (2025)](paper_Jung_2025); natural KKS boundaries |
| Mesh and time discretization | 1000 linear elements; adaptive BDF2; initial 10 s, maximum 100000 s | Project numerical choice; not a fitted physical parameter; starting proposal for this planned step |
| Surface temperature, $T_s$ | 910 K | [Jung (2025)](paper_Jung_2025) |
| Linear heat rate, $\mathrm{LHGR}$ | 25000 W/m | [Jung (2025)](paper_Jung_2025) |
| Final burnup, $B_{\mathrm{end}}$ | 0.077 | [Jung (2025)](paper_Jung_2025) |
| Burnup history | $B(t)=B_{\mathrm{end}}t/t_{\mathrm{end}}$ | Project linear-history assumption |
| Thermal boundaries | Symmetry at center; specified surface temperature | [Jung (2025)](paper_Jung_2025) |
| Initial temperature and phase state | Initial phase field $\phi(r)=0.5-0.1r/r_0$; solve KKS partition at initial composition. Start the heat solve from a linear guess with center 90 K above the surface | [Jung (2025)](paper_Jung_2025), Fig. 3a; KKS partition and compatible heat solve are project choices |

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
| Unporous U–Zr conductivity, $k_0(T,W_{\mathrm{Zr}})$ | Quadratic temperature correlation; coefficients in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas) | [Jung (2025)](paper_Jung_2025) |
| U and Zr molar masses, $M_U$, $M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol; standard atom-to-mass-fraction conversion | Inherited Step 1.7 constants; composition-conversion interpretation for [Jung (2025)](paper_Jung_2025) |
| Uniform volumetric heat source, $\dot q(B)$ | $\mathrm{LHGR}(1-B)/(\pi r_0^2)$; no composition multiplier | [Jung (2025)](paper_Jung_2025) |
| Gamma and non-gamma limiting porosities, $P_\gamma$, $P_{\alpha\beta}$ | 0.40 and 0.13 | [Jung (2025)](paper_Jung_2025) |
| Porosity growth factor, $s_P(B)$; saturation burnup, $B_P$ | $s_P=\min(B/B_P,1)$; $B_P=0.01$ | [Jung (2025)](paper_Jung_2025) |
| Porosity conductivity exponent, $n_P$ | 1.5 in $(1-P)^{n_P}$ | [Jung (2025)](paper_Jung_2025) |
| Target sodium infiltration fraction, $P_{\mathrm{Na}}^{\mathrm{target}}$ | 0.05 | [Jung (2025)](paper_Jung_2025), Baseline |
| Sodium infiltration start and end burnups, $B_{\mathrm{Na},0}$, $B_{\mathrm{Na},1}$ | 0.010 and 0.015; linear ramp between them | [Jung (2025)](paper_Jung_2025) |
| Sodium conductivity, $k_{\mathrm{Na}}(T)$; infiltration correction, $P_c$ | Expressions in this Plan’s [Jung conductivity, porosity and sodium formulas](#41-jung-conductivity-porosity-and-sodium-formulas); Celsius only in the sodium polynomial | [Jung (2025)](paper_Jung_2025) |
| Vacancy formation energy, $E_v^f$ | 1.20 eV | [Wen (2022)](paper_Wen_2022) |
| Equilibrium vacancy prefactor, $A_v$ | 1 | [Wen (2022)](paper_Wen_2022) |
| Irradiation-induced vacancy concentration, $C_v^r$ | $7.04\times10^{-7}$, constant | [Wen (2022)](paper_Wen_2022) |
| Boltzmann constant, $k_B$ | $8.617333262145\times10^{-5}\,\mathrm{eV/K}$ | Universal constant; eV units match vacancy formation energy |
| Chemical-mobility enhancement factor, $\xi(T)$ | $1+C_v^r/[A_v\exp(-E_v^f/(k_BT))]$ | [Wen (2022)](paper_Wen_2022) |
| Beta diffusivity and gamma atomic-mobility multipliers, $s_{D,\beta}$, $s_\gamma$ | Both 1 before applying the chemical enhancement | Project comparison of irradiation and fitted enhancements |
| Beta heat and gamma thermal-term multipliers, $s_{Q,\beta}$, $s_{Q,\gamma}$ | 0.617 and 1.395, retained | [Hirschhorn (2019)](paper_Hirschhorn_2019), Table 2 |

##### 4. Paper data to reproduce

Compare with DP-11 PIE and model profiles in [Jung (2025)](paper_Jung_2025), **Fig. 4**, and the fitted-enhancement calculation of Step 2.5. Wen (2022) supplies the enhancement law; this Plan does not assume that Wen provides a matching DP-11 dataset.

##### 5. Other points requiring attention

Start each case from its specified fresh-fuel state, not the preceding step’s irradiated output.

Retain approximately 583 EFPD as a scaled duration assumption. Keep the same chemical-only enhancement and constant irradiation-vacancy concentration as Step 3.1. Record two-pin comparisons, numerical sensitivities and limitations in the Part 3 ReadMe; the reader judges agreement.

## 6. Reference-data preparation

Use the paper targets named in category 4 of each step. Extract complete visible curves and resolvable experimental symbols, retaining source artwork, axis calibration, units, coordinates and exclusions in the owning step’s `reference/` directory. Keep prediction curves separate from measurements. Do not use simulation output to select or move source points.

Before comparing, identify the common spatial or temperature domain. Define any error norm and its normalization; report differences without a pass threshold. Do not extrapolate missing source endpoints or turn graphical reading precision into experimental error bars.

Use separate preparation, execution, analysis and plotting programs in `scripts/`. Plotting must operate on saved tables without rerunning simulations or extraction. End each affected ReadMe with a complete script/module/test reference, including exact commands and environments. The [Directory layout](#25-directory-layout) section of this Plan and [AGENTS.md](../AGENTS.md) apply.

## 7. References and files

These labels identify papers throughout this Plan; they never refer to sections of this document. Local PDF links are relative to `palm/doc/`.

| Paper label | Full paper title | Publication / local file |
| --- | --- | --- |
| Hirschhorn (2019) | A study of constituent redistribution in U–Zr fuels using quantitative phase-field modeling and sensitivity analysis | Journal of Nuclear Materials 523, 143–156; [PDF](paper_Hirschhorn_2019) |
| Hirschhorn (2020) | Reexamination of a U-Zr diffusion couple experiment using quantitative phase-field modeling and sensitivity analysis | Journal of Nuclear Materials 529, 151929; [PDF](paper_Hirschhorn_2020) |
| Quaini (2018) | Contribution to the thermodynamic description of the corium – The U-Zr-O system | Journal of Nuclear Materials 501, 104–131; [PDF](paper_Quaini_2018) |
| Li (2010) | Computational study of atomic mobility for the bcc phase of the U–Pu–Zr ternary system | Journal of Nuclear Materials 407, 220–227; [PDF](paper_Li_2010) |
| Mohanty (2011) | Thermotransport in gamma (bcc) U–Zr alloys: A phase-field model study | Journal of Nuclear Materials 414, 211–216; [PDF](paper_Mohanty_2011) |
| Kim (2014) | Thermal conductivities of actinides (U, Pu, Np, Cm, Am) and uranium-alloys (U–Zr, U–Pu–Zr and U–Pu–TRU–Zr) | Journal of Nuclear Materials 445, 272–280; [PDF](paper_Kim_2014) |
| Galloway (2015) | Modeling constituent redistribution in U–Pu–Zr metallic fuel using the advanced fuel performance code BISON | Nuclear Engineering and Design 286, 1–17; [PDF](paper_Galloway_2015) |
| Jung (2025) | Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration | Annals of Nuclear Energy 224, 111679; [PDF](paper_Jung_2025) |
| Wen (2022) | A phase-field model with irradiation-enhanced diffusion for constituent redistribution in U-10wt%Zr metallic fuels | Frontiers in Materials 9, 950785; [PDF](paper_Wen_2022) |

Hofman (1996) is an indirect source for irradiation duration and PIE data, cited through Hirschhorn (2019) and Jung (2025); its original measurement files are not supplied here. Dinsdale (1991), Calphad 15, 317–425, is the underlying SGTE reference; the immediate numerical source is the retained official Thermo-Calc PURE5.1 archive.

Code locations: `palm/include/kernels/ADThermalMigration.h`, `palm/src/kernels/ADThermalMigration.C` and `palm/test/tests/kernels/ad_thermal_migration/`. MOOSE’s KKS split example is `moose/modules/phase_field/test/tests/KKS_system/kks_example_split.i`; its cylindrical heat example is `moose/modules/heat_transfer/test/tests/code_verification/cylindrical_test_no1.i`.

Two-dimensional axial/radial effects, U–Pu–Zr chemistry, mechanics, fission gas and additional defect-rate equations are outside this Plan.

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
