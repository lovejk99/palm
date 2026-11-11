# U–Zr Constituent Redistribution under a Temperature Gradient: Stepwise MOOSE Reproduction Plan

> Code: PALM (MOOSE application; phase-field and heat-transfer modules), split Cahn–Hilliard form with KKS multiphase thermodynamics  
> Part 1: Hirschhorn et al. (2019), the base model, with its data sources (Li 2010, Quaini 2018, Kim 2014, Galloway 2015) and the companion diffusion-couple study (Hirschhorn 2020)  
> Part 2: Jung et al. (2025), porosity and sodium infiltration in the thermal conductivity  
> Part 3: Wen et al. (2022), irradiation-enhanced diffusion  
> Starting point: the PALM kernel `ADThermalMigration` (5 tests passing) and the archived case `problem/uzr/p1_mohanty/step1_1_kernel_swap`

---

## 1. Strategy

### 1.1 Scope and order of the papers

- Hirschhorn 2019 is the base. Jung 2025 copies its model almost verbatim, and Wen 2022 builds on it. It was solved in MARMOT on MOOSE, couples composition, phases and temperature, validates on two EBR-II pins (DP-81 and DP-11), and publishes its optimized parameters.
- Hirschhorn 2019 has no isothermal result. Li 2010, the source of its γ mobilities, and Hirschhorn 2020, an isothermal β/γ diffusion couple solved with the same model by the same group, supply the single-phase and two-phase diffusion checks that come before the temperature gradient. Quaini 2018, Kim 2014 and Galloway 2015 supply inputs that Hirschhorn 2019 cites but does not print.
- Jung 2025 is Hirschhorn 2019 with one block replaced: the uniform, burnup-dependent conductivity factor becomes a porosity- and sodium-dependent conductivity. Part 2 starts from the end state of Part 1 and changes only that block and Jung's setup.
- Wen 2022 adds one physical process, the irradiation-enhancement factor $\xi$ of the chemical mobility. Its own setup is under-specified (no γ mobility prefactor, no $L_0$, a 1.5-day run with explicit finite differences), so a literal reproduction would mostly test Wen's unreported choices. Part 3 asks Wen's actual question on the common model: can $\xi$ replace Hirschhorn's fitted, roughly tenfold mobility enhancement over the real irradiation time?
- Mohanty 2011 is not reproduced as a part. Its printed mobilities make its own Figs. 6–7 evolve 24–38 times too fast; this was established with the archived `step1_1_kernel_swap` case, whose steady state matches an independent ODE solution. Its γ thermal-mobility form, Eq. (3), is retained as the thermal-preview choice in Step 1.2. Its suitability for Hirschhorn's Fig. 7b remains to be tested in Step 1.8 (§3.3).

Each part reuses the preceding part's model components and applies its own stated initial conditions. This is a progression of models, not a restart from the final irradiated composition of the previous part.

### 1.2 Roadmap

Each row is a runnable step with an explicit purpose. Steps 1.1–1.7 have working implementations; the expanded Step 1.2 temperature/figure validation requested on 2026-11-03 is pending. Steps 1.8 onward remain planned work. The audit status and reasons for revisions are recorded in §1.5.

| Step | Physics added (or change made)                                                                    | Key data used for validation                       | Calibration / time assumption      |
| ---- | ------------------------------------------------------------------------------------------------- | -------------------------------------------------- | ---------------------------------- |
| 1.1  | Prepare simplified and original phase free-energy materials (no PDE)                             | PURE5 source coefficients, energies and derivatives | —                                  |
| 1.2  | Prepare γ tracer diffusivities and chemical mobility; thermal expression retained for later use | Li Table 2; complete Fig. 2a–c; multiple-temperature material checks | —                                  |
| 1.3  | Single-phase γ interdiffusion (isothermal couple)                                                 | Li Fig. 5b (Muller data)                           | —                                  |
| 1.4  | Two-phase β/γ KKS diffusion with a moving interface (isothermal couple)                           | Hirschhorn 2020 Table 1, Fig. 2                    | —                                  |
| 1.5  | Simplified α/β–γ KKS with one order parameter and prescribed radial temperature                    | Fig. 3 phase comparisons; reduced-model checks      | No kinetic fit; temperature pixels smoothed |
| 1.6  | + thermotransport in α, β, γ under prescribed temperature | Fig. 3 Zr/phase profile comparisons; Step 1.5 control and refinement | No new fit |
| 1.7  | + heat conduction: Kim conductivity, burnup factor $k_c$, composition-dependent power | Full Fig. 3 comparison; all four Fig. 6 temperature curves (optimized-source context); independent heat checks and refinement | No new fit; explicit quasi-steady heat assumption |
| 1.8  | + Hirschhorn's four optimized modifiers (DP-81)                                                   | Hirschhorn 2019 Figs. 4, 6, 7; DP-81 PIE           | Document time assumption |
| 1.9  | DP-11 (no new physics); closure                                                                   | Hirschhorn 2019 Fig. 5; DP-11 PIE                  | —                                  |
| 2.1  | Jung's heat source and setup, conductivity prescribed from Jung's own figure                      | Jung Fig. 5b                                       | —                                  |
| 2.2  | Jung's $k_0(T,c)$ replaces Kim's conductivity times $k_c$ ($P=0$)                                 | Jung Fig. 5, case $P=0$                            | Document time assumption           |
| 2.3  | + porosity from phase fractions                                                                   | Jung Fig. 5                                        | —                                  |
| 2.4  | + sodium infiltration (full Jung Baseline)                                                        | Jung Figs. 6, 3b; DP-81 PIE                        | —                                  |
| 2.5  | DP-11 (no new physics); closure                                                                   | Jung Fig. 4; DP-11 PIE                             | —                                  |
| 3.1  | Irradiation-enhanced diffusion $\xi(T)$ replaces the fitted mobility modifiers (DP-81, real time) | Wen Fig. 3; DP-81 PIE; Step 2.4                    | —                                  |
| 3.2  | DP-11 with $\xi(T)$ (no new physics)                                                              | DP-11 PIE; Step 2.5                                | —                                  |

### 1.3 Rules for every step

**Reporting and script-layout revision, 2026-11-06:** present results, source
values, differences and complete comparison figures without defining reproduction
success criteria. The previous thresholds were planning choices, not established
experimental accuracy requirements. Steps 1.4–1.5 now follow this policy, and
later steps must follow it. Steps 1.1–1.3, their detailed subsections below and
backups are excluded from this revision; retained historical criteria there do
not override this policy for future work. The project-wide requirements are in
[AGENTS.md](../AGENTS.md).


1. State each change explicitly. Steps 1.1–1.2 prepare materials; Steps 1.3–1.5 change geometry, thermodynamics or setup as documented below. Step 1.5 uses two KKS energies, one order parameter and a temperature-dependent α/β subdivision. Steps 1.6–1.8 add thermal migration, heat conduction and published modifiers, respectively. Necessary changes to coupling, initialization and numerical controls must be recorded alongside the new physics.
2. Separate numerical verification from paper comparison. Report published and calculated values, signed or absolute differences, units, extraction uncertainty where available, and comparison figures. Do not assign reproduction tolerances, pass/fail columns, pass counts or an overall verdict. Record run duration, conservation errors, field extrema, assembled KKS residuals and refinement changes. Preserve solver tolerances and checks that detect incomplete runs, malformed data or implementation errors; a difference from a publication is not an execution failure. Material checks cover source values and relevant temperature branches. Targeted refinements may investigate a discrepancy before the closing convergence study.
3. Printed equations come first. A printed equation is replaced only when it contradicts the paper's own figures or is mathematically impossible. Each replacement is one row in the part's "Paper issues and decisions" table, with the evidence.
4. Preserve the published parameters and state unreported assumptions. Part 1 uses Hirschhorn's published modifiers. For the unreported simulated time in Parts 1–2, start with the documented irradiation-time assumption and report any time sensitivity separately, without adjusting time to meet a success threshold. If a later calibration is performed, state the data, objective, fitted value and effect, and freeze it for subsequent steps. Part 3 uses the real irradiation time to compare the effect of $\xi$ with the published mobility enhancement.
5. No physics beyond the papers. There is no defect rate-theory PDE, no pore nucleation or growth, and no mechanics, FCCI or fission gas. Porosity and sodium act only through the thermal conductivity, and irradiation only through $\xi$.
6. Units are the same in all parts (§2.4).
7. Values marked "≈" in this plan were read by eye from the PDF figures. They are good enough to plan with, but must be replaced by digitized values (§6) before any error is computed. Values marked "expected" were precomputed from the equations of this plan and indicate what a correct implementation should give.

### 1.4 Standard checks and outputs

- Mass conservation: report $\epsilon_m=\lvert\int_\Omega c\,\mathrm dV-\int_\Omega c_0\,\mathrm dV\rvert/\int_\Omega c_0\,\mathrm dV$, including its maximum over the completed history. With `coord_type = RZ`, MOOSE integral postprocessors include the $2\pi r$ weight automatically.
- Field ranges: report minima and maxima of $c$, $\phi$, $T$ and $k$, and any excursion outside their physical domains. Explain numerical approximations such as a finite positive concentration for logarithmic energies.
- KKS consistency (from Step 1.4 on): $c=(1-h)c_{\alpha\beta}+hc_\gamma$ and equal phase chemical potentials to solver tolerance in the assembled finite-element equations. The standard KKS kernels enforce these constraints in weak form; report pointwise interpolation discrepancies separately rather than equating them with nonlinear-solver residuals.
- Every implemented step has a main input file, reproduction scripts and a `ReadMe.md`. Explain the purpose of each source, its original coefficients or extracted data, the transformations and equations, the intended use, comparisons and limitations. Preserve readable source references and generated evidence inside the step. Documentation length follows that explanation; there is no one-page limit. End each affected `ReadMe.md` with every script/module/test's purpose, inputs, outputs and exact usage, including how to plot saved results independently (§2.5).

### 1.5 Recheck history and current results

The audit was performed on 2026-11-02. The Step 1.4–1.5 rows and reporting workflow below were updated on 2026-11-06; Steps 1.1–1.3 retain their historical descriptions.

| Step | Reproduced checks | Current scientific status |
| --- | --- | --- |
| 1.1 | 56 source comparisons, 75 MOOSE unary values, 225 phase-energy/derivative values | All pass; this verifies material implementation, not the full alloy phase diagram |
| 1.2 | 30 material values and two independently extracted Li assessed-curve values | All pass; thermal-sign choice is not validated by these tracer checks |
| 1.3 | 120 h baseline and mesh/time-step refinement; mass and Boltzmann–Matano checks | Numerical checks pass; the earlier 2/3 position-pass claim was withdrawn on 2026-11-06 because the thresholds were unsupported |
| 1.4 | Published fitted-mobility case and Li-gamma replacement, each at 16.5 h | Interface 261.04 µm versus experimental 263 µm; three Fig. 7 crossing differences 0.80, 0.34 and 0.67 µm |
| 1.5 | 284 EFPD baseline and refinement; RZ mass, field ranges, fixed temperature and weak KKS diagnostics | Gamma marker 830.38 µm versus Fig. 3 value 950.77 µm; refinement changes it by 0.00162 µm |

**Step 1.2 scope revision, 2026-11-03:** the table above records the completed 2026-11-02 checks. The two readings at 1100 K are now retained as regression points, not sufficient evidence for completing Step 1.2. The revised requirement is to reproduce all three panels of Li Fig. 2 and compare the temperature dependence across each published curve. The previous restriction to two readings was a minimal-workflow choice, not a restriction in Li's paper. A single temperature cannot establish an Arrhenius slope or the curved bcc-Zr self-diffusion relation. The added work and completion criteria are specified in §3.4; until implemented, the expanded validation remains pending.

The audit corrected three concrete problems: Step 1.3's input had drifted to 180 h although the comparison requires 120 h; its analyzer warned without rejecting the wrong time; and Steps 1.3/1.5 could choose a stale profile by modification time. The default is restored to 432000 s, a different duration is rejected for the paper comparison, and final profiles are selected by the completed history's output index. The old 180 h output is retained as an exploratory archive. Step 1.1's common-tangent explanation now includes the molar-volume conversion between density derivatives and molar chemical potentials.

This plan also replaces obsolete descriptions with the implemented workflow: Step 1.2 focuses on tracer diffusion and chemical mobility; Step 1.5 uses source-pixel smoothing, local KKS initialization and a tested 10 s initial step. The 2026-11-02 audit retained the original comparison thresholds; the subsequent Step 1.3 criterion review is recorded below. The present revision removes reproduction thresholds from Steps 1.4 onward and replaces combined execution/analysis/plotting with separate programs; earlier Step 1.4–1.5 reports are archived inside each step. No thermodynamic coefficient, kinetic fit or experimental target was altered to improve agreement. The thermal-sign and modifier interpretations for future steps remain hypotheses to test, rather than results established by Steps 1.1–1.5.

**Step 1.3 criterion correction, 2026-11-06:** the former 25%-of-position outer tolerances and 10 µm middle tolerance were agent-selected planning choices, with no documented experimental or application-accuracy basis. They permitted 39.84 and 60.23 µm errors at the outer crossings while rejecting the smaller 14.52 µm central error. The arithmetic was consistent with those rules, but “2/3 passed” was not a justified statement of experimental agreement. Withdraw that claim and report absolute errors and errors normalized by the common experimental 0.1-to-0.8 width. These descriptive metrics introduce no new acceptance threshold. The simulation and digitized positions are unchanged; numerical checks pass and experimental acceptance remains unestablished pending a justified criterion. The old assessment is archived in the Step 1.3 results directory.

---

## 2. Common Framework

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

PALM's convention is the flux $\mathbf J=-M_c\nabla w+M_T\nabla T/T$: a positive $M_T$ moves Zr toward the hot side. The heat equation is solved in its quasi-steady form, because the thermal relaxation time $r_0^2\rho c_p/k\approx1$ s is many orders of magnitude below the redistribution time and none of the papers gives $\rho$ and $c_p$.

The following sign mapping is the plan's interpretation of differing printed equations and figures. Steps 1.1–1.5 do not test thermal redistribution. Step 1.6 implements this mapping and reports the resulting flux directions and source differences. Step 1.7 reports the unoptimized coupled comparison; the comparison with published optimization modifiers remains Step 1.8:

| Source | Printed | What the paper's own results require | `M_T` in PALM |
| --- | --- | --- | --- |
| Mohanty 2011, Eqs. (1), (3) | $J_T=+M_Q\nabla T/T$ with $M_Q=c(1-c)[\beta_U\widetilde Q_U^*-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^*]$ | consistent | γ phase: this expression |
| Hirschhorn 2019 Eq. (1); Jung 2025 Eq. (1) | $-M_T\nabla T/T$ inside the divergence, which reads as $M_T>0$ → hot side | standard convention, positive heat of transport → cold side (evidence in §3.3, row 1) | α, β: the printed $M_T^i$ with a minus sign; γ: Mohanty's expression |
| Wen 2022 Eq. (4) | same as Hirschhorn | not needed: Part 3 takes only $\xi$ from Wen | — |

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

In Step 1.4, use MUMPS for the LU factorization (`-pc_factor_mat_solver_type mumps`). Its pivoting handles the zero diagonal blocks introduced by the KKS constraints; native PETSc LU failed at startup with a zero pivot. MUMPS is already available in the existing PALM/PETSc build.

### 2.3 Why `ADThermalMigration` replaces `SoretDiffusion`

MOOSE's `SoretDiffusion` discretizes $\int_\Omega D\,Q\,c/(k_BT^2)\,\nabla T\cdot\nabla\psi\,\mathrm dV$ with $k_B$ hard-coded in eV/K. Expressing the papers' flux $M_T\nabla T/T$ with it needs $D=M_ck_BT/c$ and $Q=-M_T/M_c$. That mapping has three problems that grow in the multiphase model:

1. Incomplete Jacobian. The kernel differentiates only its explicit dependence on $c$ and $T$, not the derivatives of $D$ and $Q$. Here $M_T$ depends on $\phi$, $c_{\alpha\beta}$, $c_\gamma$ and $T$, and those Jacobian blocks would be missing entirely.
2. Fixed units. A hard-coded $k_B$ in eV/K forces eV-based units, while all three parts use J/mol and J/m³.
3. Artificial singularity. Splitting $M_T$ into $D\,Q\,c$ puts $1/c$ into $D$, which is singular as $c\to0$, a limit the Zr-depleted β-rich bathtub ($c\approx0.01$) actually reaches.

`ADThermalMigration` (in `include/kernels/` and `src/kernels/`) discretizes

$$

R_{\mathrm{TM}}=-\int_\Omega\frac{M_T}{T}\,\nabla T\cdot\nabla\psi\,\mathrm dV .

$$

It reads $M_T$ directly as an AD material property, accepts either sign (negative for α and β here), contains no physical constants, and obtains the full Jacobian through automatic differentiation. Its tests in `test/tests/kernels/ad_thermal_migration/` cover an exact steady state, a reversed gradient, a `PetscJacobianTester` run and equivalence with `SoretDiffusion`. The archived case `p1_mohanty/step1_1_kernel_swap` reproduces Mohanty's printed equations exactly, which was confirmed against an independent ODE steady state. MOOSE's own `ADCHSoretMobility` has the same weak form with the opposite sign; the PALM kernel is kept because its sign matches the convention of §2.1.

### 2.4 Units and conversions

| Quantity                                                                                    | Unit in PALM             | Note                                                                                     |
| ------------------------------------------------------------------------------------------- | ------------------------ | ---------------------------------------------------------------------------------------- |
| Length, time, temperature                                                                   | m, s, K                  | °C + 273.15                                                                              |
| Molar free energy $f_{\mathrm m}$, heats of transport $\widetilde Q^*$, activation energies | J/mol                    | the code uses $f=f_{\mathrm m}/V_m$ in J/m³                                              |
| Molar volume $V_m$                                                                          | m³/mol                   | $1.249\times10^{-5}$ (Hirschhorn 2019, Jung); $1.309\times10^{-5}$ (Hirschhorn 2020)     |
| Atomic mobility $\beta_i$                                                                   | m² mol/(J s)             | Li 2010: $\beta_i=\exp(Q_i/RT)/(RT)$, tracer $D_i^*=RT\beta_i$                           |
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
│   └── README.md                filled key-data tables of Part 1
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

Steps 1.4–1.5 and all subsequent step work use this structure:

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

## 3. Part 1: Hirschhorn et al. (2019), the Base Model

Goal: build the complete three-phase model step by step, from thermodynamics and isothermal diffusion to thermotransport and heat conduction, and reproduce Hirschhorn's DP-81 and DP-11 results.

### 3.1 Model

Molar free energies (J/mol; Hirschhorn Eqs. 18–19 with the corrections of §3.3; SGTE end-members in Appendix A):

$$

f_{\mathrm m,\alpha\beta}=(1-c)\,G^{\alpha\text{-U}}+c\left(38000+G^{\alpha\text{-Zr}}\right)+RT\left[(1-c)\ln(1-c)+c\ln c\right]-7000\,c(1-c)+24.0\,T-23500.0

$$

$$

f_{\mathrm m,\gamma}=(1-c)\,G^{\gamma\text{-U}}+c\,G^{\beta\text{-Zr}}+RT_{\mathrm{ref}}\left[(1-c)\ln(1-c)+c\ln c\right]+c(1-c)\left[28369.0639-14.741714\,T_{\mathrm{ref}}+4992.02639(1-2c)+2609.10711(1-2c)^2\right],
\qquad T_{\mathrm{ref}}=1010\ \mathrm K

$$

In the code and the remaining step descriptions, $f_i=f_{\mathrm m,i}/V_m$ denotes energy density in J/m³. With the same constant $V_m$ in both phases, $w=\partial f_i/\partial c_i=(\mu_{\mathrm{Zr}}-\mu_U)/V_m$; $w$ is not a molar chemical potential.

Phase field (Hirschhorn Eqs. 2–12): $h=\phi^3(6\phi^2-15\phi+10)$, $g=\phi^2(1-\phi)^2$, $F=\int\{(1-h)f_{\alpha\beta}(c_{\alpha\beta},T)+hf_\gamma(c_\gamma,T)+Wg+\tfrac{\kappa}{2}\lvert\nabla\phi\rvert^2\}\,\mathrm dV$, $\kappa=3l\sigma$, $W=6\sigma/l$ with $l=500$ µm and $\sigma=0.5$ J/m², $L=2.5\times10^{-10}$ m³/(J s). Thus $\kappa=7.5\times10^{-4}\,\mathrm{J/m}$ and $W=6000\,\mathrm{J/m^3}$. Uppercase $W$ distinguishes the barrier coefficient from solver variable `w`. The KKS constraints are $c=(1-h)c_{\alpha\beta}+hc_\gamma$ and $f'_{\alpha\beta}=f'_\gamma=w$. The α/β switch puts β above 662 °C:

$$

h_{\alpha\beta}(T)=\frac12\left[1+\tanh\frac{T-935.15}{2}\right],
\qquad
\eta_\gamma=\phi,\quad\eta_\beta=h_{\alpha\beta}(1-\phi),\quad\eta_\alpha=(1-h_{\alpha\beta})(1-\phi).

$$

Mobilities (Hirschhorn Eqs. 13–17 in PALM's sign convention). The modifiers $s$ are 1 until Step 1.8. The chemical factor 1/5 applies from Step 1.5; the following thermal expressions are implemented in Step 1.6 and are absent from the Step 1.5 PDE:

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
\beta_i=\frac{s_\beta}{RT}\exp\left(\frac{Q_i(c_\gamma,T)}{RT}\right)

$$

$Q_i$ follows Li 2010 Eq. (2) and Table 2 for the U–Zr binary:

$$

Q_i=(1-c)\,Q_i^{U}+c\,Q_i^{\mathrm{Zr}}+c(1-c)\sum_{r=0}^{3}{}^{r}Q_i^{U,\mathrm{Zr}}(1-2c)^r .

$$

| Li Table 2 (J/mol) | U | Zr |
| --- | --- | --- |
| $Q_i^{U}$ | $-107943.2-135.2T$ | $-68383.1-206.3T$ |
| $Q_i^{\mathrm{Zr}}$ | $RT\ln[3.6\times10^{-5}e^{-242400/RT}+5.3\times10^{-10}e^{-82300/RT}]$ | $RT\ln[3.2\times10^{-7}e^{-167746/RT}+1.14\times10^{-10}e^{-73741/RT}]$ |
| ${}^{0}Q_i^{U,\mathrm{Zr}}$ | $-23537.87-54.27T$ | $-277639.59+166T$ |
| ${}^{1}Q_i^{U,\mathrm{Zr}}$ | $312070.48-176.99T$ | $-81672.40+23.04T$ |
| ${}^{2}Q_i^{U,\mathrm{Zr}}$ | $-252306.31+187.94T$ | $-42148.42+36.49T$ |
| ${}^{3}Q_i^{U,\mathrm{Zr}}$ | $6979.57$ | $735973.01$ |

Heat conduction (from Step 1.7; Kim 2014 Eqs. 1, 2, 13, 14; Galloway 2015 Fig. 12):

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

$k_c(B)$ is piecewise linear: 1 at $B=0$, 0.50 at $B=0.0075$, 0.70 at $B=0.015$, then constant. The printed power factor equals **1.0000002** at $c=0.220$. With the conserved RZ mean composition, the integrated source is therefore $1.0000002\,q'(1-B)$. Retain the printed coefficients and report the $2\times10^{-7}$ rounding offset separately from numerical conservation errors.

Step 1.7 solves the quasi-steady heat balance $0=\nabla\cdot(k\,\nabla T)+\dot q$ at each redistribution time step. No density or heat-capacity coefficient is fitted. Temperature is a nonlinear unknown and must be coupled into the chemical-potential and phase-equation Jacobians as well as the AD heat/transport kernels. The initial heat profile is the beginning-of-life uniform-composition Kirchhoff solution; Fig. 3 temperature data are used only for comparison.

### 3.2 Setup and parameters

| Item | Value | Source |
| --- | --- | --- |
| Geometry (Steps 1.5–1.9) | 1-D radial, `coord_type = RZ`, $0\le r\le r_0=2170$ µm, 1000 elements | Hirschhorn §3 ("1D, axisymmetric") |
| Boundary conditions | zero flux for all composition and phase variables; $T(r_0)=T_s$ | Hirschhorn §3 |
| DP-81 | $q'=24$ kW/m, $T_s=627$ °C = 900.15 K, $B_{\mathrm{end}}=0.036$, $t_{\mathrm{end}}=284$ EFPD | Hirschhorn §2.2; EFPD from Hofman 1996 as quoted by Jung |
| DP-11 | $q'=25$ kW/m, $T_s=637$ °C = 910.15 K, $B_{\mathrm{end}}=0.077$, $t_{\mathrm{end}}\approx583$ EFPD | Hirschhorn §2.2; time scaled at the same burnup per unit power (derived) |
| Initial state | $c_0=0.22$; Step 1.5 computes local common tangents, clips the equilibrium weight, inverts $h(\phi)$ and solves the KKS partition at actual $c_0$; prescribed initial $T$ in Steps 1.5–1.6, beginning-of-life steady $T$ from Step 1.7 on | Hirschhorn §4 (22 at.%); explicit initialization choice in Step 1.5 |
| Time step | Steps 1.5–1.7: BDF2, adaptive, initial 10 s, maximum $10^5$ s; refinement initial 5 s and maximum $5\times10^4$ s. Step 1.7 lands exactly at 5112000, 10224000 and 24537600 s for 0.75, 1.50 and 3.60 at.% burnup | Step 1.5 startup/refinement checks; Step 1.7 synchronized outputs; Hirschhorn §3 gives the earlier 1 s starting choice |
| α, β kinetics | $\widetilde D_0^{\alpha}=2.0\times10^{-7}$, $\widetilde D_0^{\beta}=5.7\times10^{-5}$ m²/s; $Q_\alpha=1.7\times10^{5}$, $Q_\beta=1.8\times10^{5}$ J/mol | Hirschhorn §2.1 (Hofman) |
| α, β heats of transport | $\widetilde Q_\alpha^*=2.0\times10^{5}$, $\widetilde Q_\beta^*=4.5\times10^{5}$ J/mol | Hirschhorn §2.1 (Kim 2006, Galloway 2015) |
| γ heats of transport | $\widetilde Q_U^*=+15.06$, $\widetilde Q_{\mathrm{Zr}}^*=-105.4$ kJ/mol | Rounded Mohanty 2011 averages; retained thermal-preview choice, to be tested against Fig. 7b in Step 1.8 |
| Optimized modifiers (Step 1.8) | $s_{D,\beta}=2.722$, $s_\beta=9.981$, $s_{Q,\beta}=0.617$, $s_{Q,\gamma}=1.395$ | Hirschhorn Table 2 |

### 3.3 Paper issues and decisions

Thermodynamic choices in this table are implemented in Steps 1.1–1.7. The thermal-sign choice is implemented from Step 1.6 as an explicit interpretation; the reported differences do not establish that it is the unique explanation of the published results. Optimized-modifier choices remain provisional for Step 1.8. The approximate Fig. 7 values below are planning calculations, not outputs of the completed Step 1.7 coupled calculation.

| Item | Printed | Evidence | Decision |
| --- | --- | --- | --- |
| Sign of the thermal term, Eq. (1) | $M_T>0$ moves Zr to the hot side | Fig. 7b gives a negative effective heat of transport (−50 to −73 kJ/mol) while Zr enriches at the center; the text says the γ and β+γ regions "possess heats of transport with opposite signs" and that larger $\widetilde Q_\beta^*$ moves Zr outward (Fig. 11); Galloway 2015 states that positive heats of transport drive Zr to the cold side | keep PALM's flux convention in §2.1, including negative $M_T^{\alpha,\beta}$ and positive $M_T^\gamma$; when comparing with the paper's reported heat of transport, use $\widetilde Q_\gamma^*=-M_T^\gamma V_m/M_c^\gamma$ in PALM variables. Hirschhorn Eq. (21) prints the positive ratio; this explicit sign conversion is adopted for comparisons under PALM's flux convention |
| γ thermal mobility, Eq. (17) | $c_\gamma(1-c_\gamma)(\widetilde Q_U^*\beta_U+\widetilde Q_{\mathrm{Zr}}^*\beta_{\mathrm{Zr}})$ with Mohanty's averages | Planning calculations with Li's mobilities suggest Mohanty's form $\beta_U\widetilde Q_U^*-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^*$ times 1.395 could match Fig. 7b: expected −52, −55, −54, −75 kJ/mol at the center, 950 µm, bathtub and surface against ≈ −52, −56, −52, −73; the printed form gives +41 kJ/mol at the center | retain Mohanty's form as the explicit hypothesis in §3.1; test its sign and magnitude in Steps 1.6–1.8 |
| α/β switch, Eq. (3) | $h_{\alpha\beta}=1.0-\tfrac12\tanh[(T-T_{\alpha\beta})/2]$, which runs from 0.5 to 1.5 | Figs. 3–6: β inside where $T>662$ °C, α outside | $h_{\alpha\beta}=\tfrac12[1+\tanh((T-935.15)/2)]$ |
| α/β correction term, Eq. (18) | $-29.333333T+24106.6667$ | with it U-22Zr never becomes single-phase γ below 1060 K, contradicting the stated 693 °C transition and Figs. 2–4; Wen Eq. (10) and Jung Eq. (23) print $+24T-23500$, which puts the transition at ≈ 970 K | $+24.0T-23500.0$ |
| $f_\gamma$, Eq. (19) | "$c+G_0^{\beta\text{-Zr}}$"; $4992.02639(1-c)c$; $2609.10711[(1-c)c]^2$ | Quaini's bcc parameters, which these coefficients are, multiply $(1-2c)^k$; with $(1-c)c$ the transition drops to ≈ 942 K | $c\,G^{\beta\text{-Zr}}$, $(1-2c)$, $(1-2c)^2$ |
| Free-energy simplification | chemical mobility divided by "approximately five" | — | 5, in Steps 1.5–1.9 only; Steps 1.3–1.4 use Quaini's unsimplified energies and no factor |
| Modifier meaning, Table 2 | "$M_c^\gamma$" 9.981 and "$\widetilde D_0^\beta$" 2.722 | The planning interpretation of Fig. 7a and 7b is that 9.981 scales $\beta_U,\beta_{\mathrm{Zr}}$ (so both $M_c^\gamma$ and $M_T^\gamma$) and the 1.395 heat-of-transport factor appears explicitly in $\widetilde Q_\gamma^*$ | provisionally let $s_\beta$ multiply $\beta_i$, $s_{D,\beta}$ multiply $\widetilde D_0^\beta$ in both mobilities, and $s_Q$ multiply the heats; verify in Step 1.8 |
| Linear power | "240 W/m" | Hofman, Jung: 24 kW/m | 24 kW/m (DP-81), 25 kW/m (DP-11) |
| Simulated time | not stated | DP-81 needed 284 EFPD (Hofman, quoted by Jung) | real irradiation time (§3.2) as an explicit assumption; report any time sensitivity separately |
| Fresh conductivity, radial power | cited only (Kim 2014; Galloway 2015) | Kim Eqs. 1, 2, 13, 14 (the leading −102.0 of Eq. 14 and +2992/T of Eq. 2 checked on the PDF image and against Kim Fig. 1); Galloway Fig. 12 fit | as in §3.1 |
| SGTE end-members | cited (Dinsdale 1991); Jung's appendix prints a subset | Direct comparison with the official Thermo-Calc PURE5.1 archive confirms Appendix A's coefficients; Jung omits $T$ in logarithmic terms and has different Zr expressions | use the versioned database entries and per-row sources in Appendix A; transition checks are approximate numerical diagnostics, not the source of the coefficients |
| Initial $\phi$, $T$; heat-equation form | not given | Fig. 6a (beginning of life) | §3.2; quasi-steady heat equation |
| PIE data | captured from Hofman 1996 | Figs. 3–5 | digitize from Figs. 4 (DP-81) and 5 (DP-11) |

### 3.4 Steps

#### Step 1.1: Prepare the free energies (no PDE)

Goal: obtain two reusable thermodynamic descriptions. Each description contains the energies of the phases used later, rather than one energy for the entire alloy.

| Description | Required phase energies | Used in |
| --- | --- | --- |
| Simplified Hirschhorn, with §3.3 corrections | $f_{\alpha\beta}(c,T)$ and $f_\gamma(c,T)$ from §3.1 | Steps 1.5 onward |
| Original Quaini | $f_\alpha(c,T)$, $f_\beta(c,T)$ and $f_\gamma(c,T)$ | Steps 1.3–1.4 |

- Prepare: use the unary functions in Appendix A. For original α-U use $G_{\mathrm{Zr}}=G_{\mathrm{HSER}}^{\mathrm{Zr}}+38000$ and ${}^0L=-7000$; for β-U use $G_U=G^{\beta\text{-U}}$, $G_{\mathrm{Zr}}=G_{\mathrm{HSER}}^{\mathrm{Zr}}+3400$ and ${}^0L=27000$. Original bcc uses §3.1's γ expression with local $T$ in place of $T_{\mathrm{ref}}$ in the mixing terms. Simplified γ keeps $T_{\mathrm{ref}}=1010\,\mathrm{K}$ only in those terms; unary energies retain local $T$.
- Implement: `DerivativeParsedMaterial` expressions with composition derivatives through second order. Convert molar energies to energy density with $f=f_{\mathrm m}/V_m$. Keep all generated files in `step1_1_thermo/`.
- Minimal check: compare $f$, $\partial f/\partial c$ and $\partial^2f/\partial c^2$ against direct evaluation at just three representative points: $(c,T)=(0.02,900\,\mathrm{K})$, $(0.22,950\,\mathrm{K})$ and $(0.67,1023.15\,\mathrm{K})$. Use one element, `MaterialRealAux`, no PDE; agreement tolerance `rtol = 1e-10`, `atol = 1e-3 J/m³` after unit conversion.
- Source and branch verification: `run.py --verify-unaries` expands the three points to 15, adding 298.15, 1223 and 2127.999 K and the three uranium breakpoints (941.5, 955, 1049 K), each with ±0.001 K neighbors at $c=0.22$. It checks 56 source evaluations, 75 actual MOOSE unary values and 225 phase energies/derivatives. All pass; maximum phase absolute error is $9.54\times10^{-6}\,\mathrm{J/m^3}$. The pure-element audit reads the archived PURE5 files directly.
- Done when: both descriptions are available as checked material expressions, with units, sources and the run command recorded in `ReadMe.md`. Full phase-diagram reconstruction, figure digitization and temperature-dependent initialization tables are optional supporting work. The modified β parameter and tie-line check belong to Step 1.4; equilibrium initialization belongs to Step 1.5.

#### Step 1.2: Prepare γ tracer diffusivities and chemical mobility (no PDE)

Purpose: obtain the two species diffusion functions required by the cited Li assessment, then convert them to the mobility consumed by the phase-field equation. A single constant diffusion coefficient would discard the composition and temperature dependence used by Hirschhorn.

- Original source: Li 2010 Eq. (2), Table 2, reproduced in §3.1 and the step's `ReadMe.md`. Li is Hirschhorn's cited γ-mobility source. The signed quantity $Q_i$ already includes the Arrhenius prefactor and activation term; use $D_i^*=\exp(Q_i/RT)$ and $\beta_i=D_i^*/(RT)$, with no extra negative sign.
- Output needed for isothermal diffusion: the two tracer diffusivities and $M_c^\gamma=V_m c(1-c)[c\beta_U+(1-c)\beta_{\mathrm{Zr}}]$. The tabulated kinetic average $D_{\mathrm{kinetic}}=cD_U^*+(1-c)D_{\mathrm{Zr}}^*$ is not generally the interdiffusion coefficient. With the chosen free energy, $\widetilde D=M_c^\gamma f_\gamma''=D_{\mathrm{kinetic}}c(1-c)f_{\mathrm m,\gamma}''/(RT)$.
- Existing checks: the five states $(c,T)=(0.22,1100)$, $(0.44,974)$, $(0,1100)$, $(1,1100)$ and $(0.13,1223)$ give 30 passing MOOSE–Python comparisons. The independently extracted Fig. 2a,c readings at 1100 K are $D_U^*=6.489665\times10^{-13}$ and $D_{\mathrm{Zr}}^*=9.486492\times10^{-15}\,\mathrm{m^2/s}$ and pass the existing 0.1-decade tolerance. Retain these as regression checks. The additional work below is required before declaring the expanded Step 1.2 validation complete.

**Required source figure.** Reproduce the complete [Li 2010 Fig. 2](paper_Li_2010#page=3), journal p. 222 / PDF p. 3. It has three panels. Their mapping to the functions in the code is:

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

- Adds: the first PDE: split Cahn–Hilliard with `ADSplitCHParsed`, $f_\gamma$ of Quaini's bcc at local $T$ (Hirschhorn's $f_\gamma$ with $T$ in place of $T_{\mathrm{ref}}$), $M_c^\gamma$ with Li's mobilities, no thermotransport.
- Setup: Li Fig. 5b, Zr against U-13 at.% Zr at 1223 K for 120 h (`end_time = 432000`); 1-D Cartesian, $-1000\le x\le1000$ µm, 1000 elements; $c=0.999$ for $x<0$ and 0.13 for $x>0$ with a 2 µm tanh step.
- Key data: linear interpolation between digitized Muller symbols in Li Fig. 5b gives positions −184.97, −6.91 and +279.83 µm at $x_U=0.1$, $0.5$ and $0.8$, respectively. Reference CSVs and the source artwork are in `step1_3_gamma_couple/reference/`; estimated reading uncertainty is 10 µm and 0.01 atom fraction, not experimental error bars. The 50 % crossing is distinct from the Matano plane, which is defined by mass balance.
- Model comparison: retain Quaini's original γ energy and Li's unmodified mobilities. Li used Chevalier's energy, so this combination is not an exact reproduction of Li's calculation. The computed crossings are −145.13, +7.61 and +219.61 µm; the 10–80 % width is 21.5 % narrower than the experimental width. Its squared width ratio is approximately 0.616, a descriptive diffusivity scale estimate rather than a concentration-dependent diffusivity ratio or a fitted correction.
- Assessment: report absolute crossing errors 39.84, 14.52 and 60.23 µm at U fractions 0.1, 0.5 and 0.8. Using the common experimental width of 464.80 µm gives 8.57%, 3.12% and 12.96%; the middle crossing is the closest match. The simulated width is 364.74 µm, a 100.06 µm (21.53%) shortfall. The former 25%-of-position / 10 µm rules are withdrawn because they lacked a documented scientific acceptance basis. The 10 µm position-reading and 0.01 composition-reading estimates are not experimental error bars or a complete uncertainty for an interpolated crossing. Do not turn them into a new pass/fail threshold. Acceptance must instead be justified using measurement uncertainty and/or an application accuracy requirement with a consistent metric. Until then, record `paper_validation_status = not_established`, `paper_validation_passed = null`, the quantitative errors, and the separate numerical-check status.
- Sanity: $\epsilon_m<10^{-6}$; the Boltzmann–Matano analysis in the step's `analyze.py` returns the input $\widetilde D(c)=M_c^\gamma\,\partial^2 f_\gamma/\partial c^2$ within 10 % over $0.2\le c_\gamma\le0.9$, using the materials from Steps 1.1–1.2. Exclude the nearly flat terminal tails where inversion is ill-conditioned. The completed run has mass error $2.31\times10^{-14}$ and maximum diffusivity error 2.20 %. Refining to 2000 elements and reducing the maximum step from 1800 to 900 s changes the three crossings by at most 0.010 µm, too little to explain the observed position discrepancies. These are implementation checks, not experimental accuracy bounds. The analyzer rejects a different duration. The earlier 648000 s run is retained under `results/archive_180h_before_audit/`; it is not the Fig. 5b validation result.

#### Step 1.4: Two-phase β/γ KKS diffusion (isothermal couple)

- Adds: KKS with one order parameter and a moving β/γ interface, without a temperature gradient. Thermodynamics: Quaini's β-U (with Hirschhorn 2020's ${}^0L_\beta=21500$) and bcc at local $T$; $V_m=1.309\times10^{-5}$ m³/mol.
- Setup (Hirschhorn 2020 §3–4): β-U against U-18.6 at.% Zr (γ) at 750 °C for 16.5 h; 1-D Cartesian, $-161\le x\le839$ µm, 1000 elements, initial interface at 339 µm (tanh profile of Hirschhorn 2020 Eq. 14 for $c$ from 0 to 0.186 and $\phi$ from 0 to 1). Interface $l=10$ µm, $\sigma=1$ J/m², $\alpha=2.94$, so $\kappa=3l\sigma/\alpha$ and $W=6\alpha\sigma/l$; $L=10^{-9}$ m³/(J s). Mobility $M=(1-h)M_\beta+hM_\gamma$ with the fitted forms of Hirschhorn 2020 Eqs. 15–16, $M_\beta=c_\beta(1-c_\beta)(8\times10^{-19}c_\beta^2+10^{-23})$ and $M_\gamma=c_\gamma(1-c_\gamma)[0.11(0.186-c_\gamma)^{24}+10^{-22}]$ m⁵/(J s).
- Key data (Hirschhorn 2020 Table 1, experiment; the paper's own simulation in parentheses): phase plane $x_P=263$ (260) µm; peak $\lvert\widetilde J/\rho\rvert=40$ (41) $\times10^{-6}$ µm/s; $\widetilde D^{\mathrm{eff}}_\beta=60$ (67) and $\widetilde D^{\mathrm{eff}}_\gamma=30$ (33) $\times10^{-15}$ m²/s; isoconcentration step at the interface from $c\approx0.02$ to $\approx0.04$ (Fig. 2).
- Thermodynamic comparison: at 1023.15 K, the modified β interaction parameter ${}^0L_\beta=21500$ J/mol gives a β/γ tie-line of 0.020095/0.039596, compared with the approximate 0.02/0.04 compositions described by Hirschhorn 2020. The original 27000 J/mol case gives 0.006553/0.022510 and remains a separate parameter case. Report both pairs and their differences; the stated 2–4 at.% gap is not an exact digitized measurement.
- Report: experimental, paper-simulation and PALM values for $x_P$, peak flux and $\widetilde D^{\mathrm{eff}}$, with absolute differences. Use Boltzmann–Matano as in Hirschhorn 2020 Eqs. 17–23, excluding $0.01\le\phi\le0.99$.
- Completed result: PALM gives $x_P=261.04$ µm, peak flux $40.22\times10^{-6}$ µm/s, and effective diffusivities $66.79\times10^{-15}$ and $32.05\times10^{-15}$ m²/s for beta and gamma. The modified-energy tie-line is 0.020095/0.039596; the 27000 J/mol case remains unchanged in Step 1.1. These runs reproduce the published fitted mobilities without performing another fit. Because those mobilities were calibrated to the same experiment, this is a reproduction check, not an independent prediction of that experiment.
- Diagnostics and second comparison: normalized assembled KKS residuals are at most $6.5\times10^{-15}$; nodal discrepancies are reported separately in `results/summary.json`. Replacing $M_\gamma$ by the Li-based form (Hirschhorn 2020 Eq. 25) gives the second composition profile for comparison with the "DICTRA γ" curve in Fig. 7. At $c=0.08$, $0.12$ and $0.16$, digitized positions are 339.56, 370.81 and 388.68 µm; PALM gives 340.35, 371.15 and 389.35 µm, with absolute differences 0.80, 0.34 and 0.67 µm. The source image, extraction method and reference CSVs are retained in `step1_4_beta_gamma_couple/reference/`.
- Numerical details: both runs reach 59400 s with relative mass error below $3\times10^{-15}$. Initial pure U is represented by $c=10^{-8}$ to keep ideal-solution logarithms finite; no energy expression is changed. The largest transient order-parameter overshoot is $7.19\times10^{-7}$, reported as a numerical diagnostic. From `step1_4_beta_gamma_couple/`, run `scripts/run.py`, then `scripts/analyze.py`, then `scripts/plot.py` with Python in the `moose` environment. Source extraction is an independent `scripts/digitize.py` command. The `ReadMe.md` ends with exact usage for all programs.

#### Step 1.5: Simplified KKS with a prescribed radial temperature

This step tests the reduced radial model before adding thermal migration. It uses one order parameter between the combined α/β energy and γ; $h_{\alpha\beta}(T)$ only subdivides the non-gamma field for kinetics and reporting. It is not a three-independent-order-parameter KKS system.

- Physics and setup: simplified energies from Step 1.1, $h$ of order five, simple double-well barrier, $V_m=1.249\times10^{-5}\,\mathrm{m^3/mol}$, $l=500\,\mathrm{\mu m}$, $\sigma=0.5\,\mathrm{J/m^2}$, $W=6000\,\mathrm{J/m^3}$, $\kappa=7.5\times10^{-4}\,\mathrm{J/m}$ and $L=2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$. Use the chemical mobility in §3.1 divided by 5, all optimization modifiers 1. No thermal migration or heat-conduction equation is present.
- Geometry and duration: 1000 linear elements in 1-D RZ, $0\le r\le2170\,\mathrm{\mu m}$, zero-flux composition and phase boundaries, initially $c_0=0.22$, run for 284 EFPD = 24537600 s. This duration comes from Jung's quotation of Hofman; Hirschhorn does not report its simulated time.
- Temperature source: `scripts/digitize.py` extracts the original 1033 × 762 Fig. 3 raster (PDF p. 6, journal p. 148), retaining 498 grey-curve pixel readings and their axis calibration. Black experimental stars and nearby grey edges are excluded. The prescribed field is a constrained even quartic fitted to those pixels alone:

$$

T(r)=900.15+74.82323447291938\left[1-\left(\frac{r}{R}\right)^2\right]
+4.526984207737838\left[1-\left(\frac{r}{R}\right)^4\right],\qquad
R=0.002170\,\mathrm m.

$$

Here temperature is in kelvin. The fit enforces symmetry at the center and 627 °C at the surface; it gives 706.3502 °C at the center. Pixel residuals are 0.1707 K RMS and 0.6011 K maximum; these describe the reconstruction error without an acceptance threshold. Raw, piecewise-linear raster interpolation produced artificial spatial forcing through the chemical-potential gradient, so the smooth reconstruction is used. This is a fit to source temperature data, not a kinetic fit to the simulated phase fields. Original pixels, coefficients and diagnostic runs remain available.

- Initialization: solve common tangents at each local temperature; set $h_{\mathrm{eq}}=\operatorname{clip}[(c_0-c_{\alpha\beta}^{\mathrm{eq}})/(c_\gamma^{\mathrm{eq}}-c_{\alpha\beta}^{\mathrm{eq}}),0,1]$ and invert $h(\phi)$ to obtain $\phi$. Then solve both KKS constraints at actual $c_0$, including nodes with an absent phase. `scripts/thermodynamics.py` generates `results/initial_conditions.csv`; no pre-existing Step 1.1 initialization table is required.
- Numerical controls: BDF2, monolithic Newton and MUMPS LU, adaptive initial step 10 s and maximum step 100000 s. A 1 s start produced a transient order-parameter overshoot; the documented 10 s start removes it without changing the PDE, material parameters or initial composition. Refinement uses 2000 elements, initial 5 s and maximum 50000 s.
- Observables: compare the published field $\eta_\gamma=\phi$, not the interpolation weight $h(\phi)$. Define the gamma-edge marker as the $\phi=0.75$ crossing before the simulation comparison; the original visual estimate “pure gamma to approximately 960 µm” was not a precise crossing definition.

| Fig. 3 quantity | Digitized source | Step 1.5 | Absolute difference |
| --- | --- | --- | --- |
| Gamma marker, $\phi=0.75$ | 950.77 µm | 830.38 µm | 120.39 µm |
| Alpha/beta equal-fraction position | 1640.47 µm | 1642.44 µm | 1.97 µm |
| $\phi$ at 1250 µm | 0.45854 | 0.46426 | 0.00572 |
| $\phi$ at 1900 µm | 0.41692 | 0.41178 | 0.00514 |

The numerical diagnostics are relative RZ mass error $5.55\times10^{-15}$, no order-parameter overshoot, maximum normalized weak KKS residual $9.32\times10^{-12}$, and unchanged prescribed temperature. Away from the gamma marker by 250 µm and the α/β switch by 50 µm, the maximum difference from local lever-rule $\phi$ is 0.0003341 over 725 nodes. These exclusion distances define the diagnostic sampling region; they are not success criteria.

Refinement changes the gamma marker by 0.00162 µm and gives maximum coarse-node profile changes below $9.56\times10^{-5}$ in $c$ and $1.55\times10^{-4}$ in $\phi$. It therefore does not explain the 120.39 µm paper discrepancy. Fig. 3 is a full-model prediction with thermal migration and evolving temperature, while this reduced step omits both. That difference limits a direct validation claim; it does not prove which omitted term or modeling choice causes the discrepancy.

From `step1_5_kks_prescribed_T/`, use these separate commands:

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --refine
conda run --no-capture-output -n moose python -B scripts/analyze.py --refine
conda run --no-capture-output -n moose python -B scripts/plot.py --refine
```

Omit `--refine` for the baseline alone. To redraw saved results, run only the
plotting command. `scripts/digitize.py` explicitly rebuilds the source extraction
and temperature reconstruction when needed. The `ReadMe.md` ends with the
purpose, inputs/outputs and usage of each script and the tests. Current JSON/CSV
reports contain numerical diagnostics and source differences without reproduction
thresholds or verdicts. A paper discrepancy does not cause a nonzero exit status;
actual execution and data-integrity failures still do. Steps 1.6–1.8 will report
how adding thermal migration and evolving temperature changes these results.

#### Step 1.6: Thermotransport in α, β and γ

Implemented on 2026-11-10 in `step1_6_thermotransport/`. Add
`ADThermalMigration` with $M_T$ of §3.1 to the Step 1.5 KKS mass balance.
Retain its fixed reconstructed temperature, fresh initial fields, 284 EFPD
assumption, simplified energies, chemical factor 1/5 and all optimization
modifiers equal to 1. The natural boundary condition is zero total flux.
The thermal mobility itself has no factor 1/5.

- Sources and interpretation: Hirschhorn Eqs. 13–17 supply phase weighting,
  alpha/beta diffusivities and heats; Li Table 2 supplies gamma atomic mobilities;
  Mohanty supplies the atomic heat averages and the adopted gamma subtraction.
  Use 200000/450000 J/mol for alpha/beta and the inherited rounded
  +15060/−105400 J/mol for U/Zr. Negative pure-alpha/beta thermal mobilities and
  positive pure-gamma thermal mobility follow §3.3's stated interpretation.
  This is not a literal implementation of Hirschhorn's printed Eq. 17 plus sign.
- Source data: extract the complete original Fig. 3 raster, retaining phase and
  temperature data and adding 612 columns of the solid black Zr prediction over
  5.97–2129.33 µm. Store pixel guides, calibration and exclusions independently
  of the simulation. Exclude experimental stars; the largest interpolated gap
  is 76.75 µm. Do not extrapolate the reference endpoints. The full curve and
  extraction overlay are generated by the plotting program.
- Execution: 1000 elements, BDF2, initial 10 s and maximum 100000 s, ending at
  24537600 s. A zero-thermal-flux control uses identical settings. Refinement
  uses 2000 elements, initial 5 s and maximum 50000 s.

| Observable | Digitized Fig. 3 prediction | Step 1.6 | Signed difference |
| --- | --- | --- | --- |
| Zr at 500 µm | 0.257850 | 0.254790 | −0.003060 |
| Zr at 1250 µm | 0.201436 | 0.212871 | +0.011435 |
| Zr at 1900 µm | 0.220858 | 0.219451 | −0.001407 |
| Minimum Zr | 0.094157 | 0.026938 | −0.067218 |
| Position of minimum (µm) | 980.955 | 805.070 | −175.885 |
| $\phi=0.75\text{ marker position }(\mathrm{\mu m})$ | 950.768 | 780.532 | −170.237 |
| Alpha/beta equal-fraction position (µm) | 1640.473 | 1642.443 | +1.971 |

Report the actual profile minima rather than restricting the search to a window
around the expected source dip. Relative to Step 1.5, radial-weighted mean Zr
changes by +0.036633 over 0–750 µm, −0.005486 over 1150–1500 µm and −0.001081
over 1800–2170 µm. The center changes from 0.21762 to 0.25650. Although the outer
band mean changes little, the surface value is 0.16193; show the full boundary
region rather than inferring an unchanged profile from the mean.

The final thermal flux is inward at 500 µm, outward at 1250 µm, and weakly inward
at 1900 µm, where the gamma contribution outweighs alpha. Flux tables retain
chemical and phase-weighted thermal contributions evaluated at finite-element
Gauss points. The full source-coordinate RMS composition difference is 0.03984;
the maximum absolute difference is 0.22522. These are descriptive results, with
no reproduction acceptance threshold or verdict.

The zero-thermal-flux control recovers Step 1.5's concentration and phase
profiles exactly. Shared MOOSE materials and the independent Python evaluator
differ by at most $9.22\times10^{-15}$ relatively over 48 values at six states.
These are implementation checks. Main-run mass change is $5.55\times10^{-15}$
relatively, maximum normalized weak KKS residual is $1.01\times10^{-14}$, and
temperature is unchanged. Refinement shifts the gamma marker by 0.00706 µm and
the nodal minimum by 1.085 µm; it changes minimum Zr by 0.000124 and gives a
maximum concentration difference of 0.000767 at the surface. These changes do
not explain the large depth/position difference from Fig. 3. The fixed
end-of-life temperature omits the paper's changing thermal history, and the
unreported duration and thermal interpretation remain explicit limitations.
No coefficient or duration is fitted to the observed discrepancy.

From `step1_6_thermotransport/`:

```bash
conda run --no-capture-output -n moose python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --zero-thermal --refine
conda run --no-capture-output -n moose python -B scripts/analyze.py --zero-thermal --refine
conda run --no-capture-output -n moose python -B scripts/plot.py --zero-thermal --refine
```

Reuse saved reference data to skip extraction. Omit the flags for the main case
alone. Plotting can run independently from existing tables. `scripts/run.py --materials-only` and `scripts/analyze.py --materials-only` execute and compare
the uniform material probes separately. The step's `ReadMe.md` includes original
data/formulas, source purpose, sign interpretation, figures, diagnostics and a
final inventory of every script/module/test with its exact usage.

#### Step 1.7: Heat conduction

**Implemented 2026-11-11** in
`problem/uzr/p1_hirschhorn/step1_7_heat`.

Adds nonlinear $T$ with $k=k_c(B)k_{\mathrm{U-Zr}}$, the composition- and
burnup-dependent source of §3.1, and $T(r_0)=900.15\,\mathrm{K}$.
The DP-81 setup, adopted 24 kW/m power, assumed 284 EFPD duration,
chemical factor 1/5, thermal-sign interpretation, and unit optimization
modifiers are retained. This is the implemented pre-optimization baseline;
source differences are reported without a reproduction verdict.

**Source use and revision of the comparison.** Hirschhorn §2.2 cites Kim
2014 (reference 46) for fresh-fuel conductivity and Galloway 2015
(reference 16) for composition-dependent power. The step's ReadMe prints
their original formulas and coefficients, explains the atom-to-weight-fraction
conversion, and identifies every assumption. The source transcription and
PDF hashes are retained in `reference/heat_sources.json`. Fig. 3 supplies
the direct unoptimized end-of-life comparison. Fig. 6 supplies **all four
complete temperature curves**, with original pixel coordinates and extraction
overlays. Fig. 6 uses optimized modifiers, so it provides temperature-history
context rather than an identical-parameter comparison.

| Burnup (at.%) | Coupled center (°C) | Fig. 6 reading (°C) | Calculated − source (K) | Independent frozen-composition center (°C) |
| --- | --- | --- | --- | --- |
| 0 | 685.950 | 686.183 | −0.233 | 685.950 |
| 0.75 | 740.868 | 737.988 | +2.880 | 741.048 |
| 1.50 | 708.658 | 705.094 | +3.565 | 709.061 |
| 3.60 | 706.768 | 701.498 | +5.270 | 707.374 |

The source center readings are medians of retained pixels within 40 µm of
the center; they replace the previous rounded planning estimates.
The final Fig. 3 temperature-curve RMS difference is 0.304 K.
The final Zr minimum is 0.12046 at 850.64 µm, compared with the extracted
source minimum 0.09416 at 980.96 µm. The calculated $\phi=0.75$ marker is
819.05 µm, compared with 950.77 µm in the source. The full composition,
phase and temperature curves, fluxes, radial-zone averages, source differences,
and surface composition are retained in the step's results.

**Initialization and coupling changes.** Begin from fresh $c=0.22$ and the
uniform-composition heat solution at $B=0$, then compute the local KKS state.
Do not use the evolved Step1_6 state or its prescribed end-of-life temperature
as the Step1_7 initial condition. The temperature history rises to its maximum
at 0.75 at.% and then decreases. Explicit temperature couplings are added to
`KKSSplitCHCRes`, `KKSPhaseChemicalPotential` and `KKSACBulkC`;
`KKSACBulkF` also couples temperature. The independent energy evaluator is
extended to 1100 K using the existing Step1_1 unary branches, since the
calculated peak exceeds its former 1000 K reporting range.

**Numerical evidence.** The baseline and combined mesh/time refinement use
1000/2000 elements and maximum time steps of 100000/50000 s. Both land at
the conductivity breakpoints and final burnup. The baseline maximum relative
Zr-mass change is $8.88\times10^{-15}$. The source integral follows
$1.0000002\,q'(1-B)$, including the printed-fit rounding described in §3.1.
At the nonzero comparison burnups, the largest free-node heat residual
normalized by total power is $2.29\times10^{-12}$; the sampled initial
continuum profile has a separate discretization residual.

The combined refinement changes the final center Zr fraction by −0.00001195,
the minimum fraction by +0.00004246, the gamma marker by +0.01536 µm,
and the final center temperature by +0.000019 K. The minimum position
remains 850.64 µm on both meshes. Maximum absolute final-profile differences
are 0.000726 in Zr fraction, 0.000735 in $\phi$, and 0.000497 K in temperature.
The largest Zr difference occurs at the surface, whose fraction changes
from 0.161345 to 0.162071. The ReadMe includes the complete refinement table
and figure; these differences describe numerical sensitivity without an
acceptance threshold.

For uniform composition, compare complete MOOSE temperature profiles at all
four burnups with the independent Kirchhoff-integral solution. Their maximum
differences range from 0.0000853 to 0.0001622 K. A separate constant-conductivity,
uniform-source case differs from
$T(r)=T_s+\dot q(r_0^2-r^2)/(4k)$ by at most 0.0000696 K.
Report the boundary heat reaction and the last-element gradient estimate
separately. The PETSc Jacobian comparison uses `-mat_fd_type ds` because of
the mixed variable scales; its relative differences are about $10^{-7}$.
These are implementation diagnostics, not thresholds for agreement with
a publication.

From the step directory:

```bash
conda run --no-capture-output -n moose python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --refine
conda run --no-capture-output -n moose python -B scripts/analyze.py --refine
conda run --no-capture-output -n moose python -B scripts/plot.py --refine
```

Extraction can be skipped when stored references exist. Plotting can be rerun
from saved analysis/reference tables alone. Separate `scripts/run.py --checks-only`
and `scripts/analyze.py --checks-only` commands execute and analyze the five
stationary heat cases. `scripts/run.py --jacobian-only` runs the small Jacobian
comparison. The ReadMe ends with the purpose, inputs, outputs, environment,
flags and exact usage of every script, library module and test.

#### Step 1.8: Optimized modifiers (DP-81)

- Adds: Hirschhorn's Table 2 modifiers (§3.2). Nothing else changes.
- Key data (Hirschhorn Fig. 4 at 3.6 at.%): Zr ≈ 0.44 for $r\lesssim850$ µm (PIE ≈ 0.45–0.50); γ edge ≈ 930 µm; β-rich bathtub ($\eta_\beta\approx1$) at ≈ 1100–1350 µm with Zr ≈ 0.01–0.02; Zr ≈ 0.18–0.20 at ≈ 1370–1550 µm, peak ≈ 0.25 at ≈ 1620 µm, ≈ 0.21 in α+γ; α/β switch ≈ 1650 µm; center ≈ 701 °C. Fig. 6: center Zr ≈ 0.30, 0.37, 0.44 at 0.75, 1.5, 3.6 at.%. Fig. 7a: effective γ diffusivity ≈ $2.5\times10^{-14}$ m²/s at the center and ≈ $8\times10^{-16}$ m²/s at the surface; Fig. 7b: effective γ heat of transport ≈ −52, −56, −52 and −73 kJ/mol at the center, 950 µm, bathtub and surface. Compare these only after the published modifiers are applied.
- Report: zone edges, γ-zone Zr, bathtub minimum, center temperatures and their source differences. Plot the full profiles alongside Hirschhorn's curves and DP-81 PIE, and report the $L_2$ error with its domain and normalization.
- State the assumed $t_{\mathrm{end}}$. If time sensitivity is investigated, retain the baseline and report each time and resulting profile separately; do not adjust time to satisfy a threshold.

#### Step 1.9: DP-11 and Part 1 closure

- Change: DP-11 conditions of §3.2 only; no new physics and no fitting.
- Key data (Hirschhorn Fig. 5): Zr ≈ 0.53 for $r\lesssim950$ µm (PIE ≈ 0.48); γ edge ≈ 1040 µm; bathtub ≈ 0.01 at ≈ 1050–1400 µm; Zr ≈ 0.13–0.20 at ≈ 1400–1700 µm with a peak ≈ 0.30 at ≈ 1750 µm; ≈ 0.20 at ≈ 1800–2100 µm; center ≈ 706 °C.
- Report: zone edges, γ-zone Zr, center temperature, source differences and the full DP-11 profiles.
- Closure: run Step 1.8 with 500, 1000 and 2000 elements and the maximum time step × 1, ½, ¼ (burnup kinks always hit). Report changes in key values and profiles across refinements, with the mesh/time-step settings. Write `p1_hirschhorn/README.md`.

---

## 4. Part 2: Jung et al. (2025), Porosity and Sodium Infiltration

Goal: starting from the Step 1.8 model, replace Hirschhorn's uniform conductivity factor by Jung's porosity- and sodium-dependent conductivity and reproduce Jung's DP-81 parameter study.

### 4.1 Model changes

Jung keeps Hirschhorn's thermodynamics, interface parameters and "optimized mobilities" (Jung §2.1 and Tables 2–3), so everything in §3.1 stays except the conductivity, the heat source and the setup:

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

| Item | Value | Source |
| --- | --- | --- |
| DP-81 | LHGR 24 kW/m, $T_s=900$ K, $B_{\mathrm{end}}=0.036$ | Jung §3 |
| DP-11 | LHGR 25 kW/m, $T_s=910$ K, $B_{\mathrm{end}}=0.077$ | Jung §3 |
| Initial state | $c=0.23$; $\phi$ linear from 0.5 (center) to 0.4 (surface); $T$ linear from 990 K to 900 K (initial guess only) | Jung §4, Fig. 3a |
| Sodium level | 0.05 (Baseline), 0.25, 0.50, as fractions | Jung §4 |
| Simulated time | not reported; start from 284 EFPD | documented assumption; any sensitivity reported in Step 2.2 |

### 4.2 Paper issues and decisions

| Item | Printed | Evidence | Decision |
| --- | --- | --- | --- |
| α/β switch, Eqs. 3–4 | same inversion as Hirschhorn | Fig. 3a: β inside ($T>935$ K), α outside | as Part 1 |
| $g(\phi)$, Eq. 8 | $\phi^2(1-\phi^2)$, not a double well on $[0,1]$ | Hirschhorn Eq. 7 prints $\phi^2(1-\phi)^2$ | $\phi^2(1-\phi)^2$ |
| Appendix A | logarithmic terms lack $T$; A.3 has constant 4474.461 and cubic coefficient $-9.792\times10^{-9}$; A.4 equates the two Zr functions | Official PURE5.1 uses distinct hcp and bcc Zr functions. Its bcc expression has constant −525.539 and cubic coefficient $-9.729\times10^{-9}$, so Jung's A.3 is not exactly bcc Zr plus 5000 J/mol. The coefficient/source audit is in this plan's Appendix A | retain the directly sourced SGTE expressions from Part 1; do not use Jung's appendix as the coefficient authority |
| Sign convention, Eq. 1; γ heats of transport | as Hirschhorn; γ values not given | the Fig. 3b bathtub needs opposite signs in γ and β; Jung follows Hirschhorn's "equations and optimized values" | as Part 1 |
| Eq. 31 layout | "3$P_{\mathrm{Na}}$" stacked over "$(1-P)$" | the reading $3P_{\mathrm{Na}}/(1-P)$ gives the ≈ −20 K center shift of Fig. 6b for 50 % versus 5 % sodium; $3P_{\mathrm{Na}}(1-P)$ gives ≈ −13 K (hand estimate) | $3P_{\mathrm{Na}}/(1-P)$, with $P_{\mathrm{Na}}$ the infiltration level as a fraction |
| Eqs. 34–35, $W_{\mathrm{Zr}}(c)$ | circular definition | Jung's own $k$ in Fig. 5c is 15–30 % higher than Eqs. 27–30 with the standard conversion (and than Kim's correlation): $P=0$ center 40 against ≈ 31 W/(m K) | standard conversion; expect the center ≈ 13 K above Jung's, so report both absolute temperatures and temperature-rise ratios |
| Coefficient names | text $a_0,a_1,a_2$, equations $a_1,a_2,a_3$ | — | $a_1,a_2,a_3$ |
| Heat equation | transient form, no $\rho$, $c_p$ | thermal time ≈ 1 s | quasi-steady |
| Geometry | "one-dimensional", $\dot q$ normalized by $\pi r_0^2$ | Jung's own $k(r)$ from Fig. 5c gives the Fig. 5b center temperatures only in RZ (943 and 976 K); a slab gives ≈ 1050 K | RZ |
| Heat source | uniform, no composition factor | differs from Hirschhorn's | as printed by Jung |
| Simulated time | not reported ("considerably shorter" than the experiment) | — | document the assumed duration and any time sensitivity |
| Units of $c$ in the abstract | "0.17 at%" and "0.7 at%" | Fig. 5a center 0.47 → 0.31 ($P=0$); Fig. 6a center 0.47 → 0.405 (50 % sodium) | use the figure values (atom fraction) |
| Surface Zr drop ($r/r_0>0.95$), over-predicted surface α | acknowledged by Jung | — | reproduce, do not fix |

### 4.3 Steps

#### Step 2.1: Jung's heat source with a prescribed conductivity

- Change: Jung's setup (§4.1) and heat source; $k(r)$ prescribed from digitized Jung Fig. 5c for the $P=0$ and Baseline cases; no phase field. $\dot q$ at $B=0.036$ is $1.564\times10^{9}$ W/m³.
- Key data (Jung Fig. 5b): center $T_c\approx943$ K ($P=0$) and ≈ 977 K (Baseline).
- Expected: 943 K and 976 K; a slab would give ≈ 1050 K for the Baseline.
- Report: the two center temperatures, their differences from Fig. 5b, and the complete radial temperature curves.
- Sanity: the RZ integral of $\dot q$ equals $\mathrm{LHGR}(1-B)=23.14$ kW/m.

#### Step 2.2: Jung's $k_0(T,c)$ without porosity

- Adds: the coupled model of Step 1.8 with $k=k_0(T,c)$ in place of $k_c(B)k_{\mathrm{U\text{-}Zr}}$ ($P=0$, $P_{\mathrm{Na}}=0$; Jung's $P=0$ case keeps 5 % sodium, worth ≈ 1 K).
- Duration: start with $t_{\mathrm{end}}=284$ EFPD, explicitly an assumption for Jung's unreported simulated time. Report any time sensitivity separately. Carry the documented duration into Steps 2.3–2.5 so conductivity effects can be compared consistently.
- Key data (Jung Fig. 5, $P=0$): $T_c\approx943$ K; center Zr ≈ 0.31, falling to ≈ 0.25 near $r/r_0\approx0.25$; no Zr bathtub and no single-γ zone; $k\approx40$–42 W/(m K).
- Report: center Zr, the presence and depth of a bathtub, $T_c$ (≈ 956 K expected, §4.2), and the ratio of $k(r)$ to Fig. 5c (≈ 0.75–0.8 expected), alongside source differences and full profiles.

#### Step 2.3: Porosity from phase fractions

- Adds: $(1-P)^{1.5}$ in $k$. First constant $P=0.1$, 0.2, 0.3 from $t=0$ (no ramp), then the phase-dependent $P$ with the ramp $s_P(B)$, which is the Baseline without sodium ($P_{\mathrm{Na}}=0$; Jung's 5 % is worth 2–3 K).
- Key data (Jung Fig. 5). The temperature-rise comparison uses the center rise $\Delta T_c=T_c-900$ K divided by the $P=0$ rise of Step 2.2, which is insensitive to the conductivity offset of §4.2.

| Case | $T_c$ (K) | $\Delta T_c/\Delta T_c(P=0)$ | Center Zr | γ-only zone at the center |
| --- | --- | --- | --- | --- |
| $P=0.1$ | ≈ 951 | 1.19 | ≈ 0.36 | no |
| $P=0.2$ | ≈ 960 | 1.40 | ≈ 0.43 | no ($\phi\approx0.71$) |
| $P=0.3$ | ≈ 973 | 1.70 | ≈ 0.47 | yes |
| $P(\eta)$, Baseline without sodium | ≈ 977 | 1.79 | ≈ 0.47 | yes |

- Report: temperature-rise ratios, center Zr, γ-only zone extent and differences from Fig. 5 for every case, with the complete profiles.
- Sanity: after the ramp $P$ stays in $[0.13,0.4]$; the kink at $B=0.01$ is resolved.

#### Step 2.4: Sodium infiltration (full Jung Baseline)

- Adds: $P_c$ (Jung Eqs. 31–32) with the sodium ramp between $B=0.01$ and 0.015, for $P_{\mathrm{Na}}^{\mathrm{target}}=0.05$ (Baseline), 0.25 and 0.50.
- Key data (Jung Fig. 6), with the same temperature ratio as Step 2.3 relative to the 5 % case:

| Sodium | $T_c$ (K) | $\Delta T_c/\Delta T_c(5\,\%)$ | Center Zr | Center $\phi$ | Center $k$ (W/(m K)) |
| --- | --- | --- | --- | --- | --- |
| 5 % | ≈ 977 | 1 | ≈ 0.47 | 1.0 | ≈ 15 |
| 25 % | ≈ 962 | 0.81 | ≈ 0.47 | ≈ 0.82 | ≈ 21 |
| 50 % | ≈ 956 | 0.73 | ≈ 0.405 | ≈ 0.65 | ≈ 27 |

- Baseline against Jung Fig. 3b: center Zr ≈ 0.47 rising to ≈ 0.51 at $r/r_0\approx0.38$; Zone I/II boundary $r/r_0\approx0.40$; bathtub Zr ≈ 0.02 at $r/r_0\approx0.53$–0.63; Zone II/III boundary ≈ 0.64; Zone III Zr ≈ 0.22; surface drop beyond $r/r_0\approx0.95$. Report the $L_2$ error against the DP-81 PIE (Chang 1994, as plotted by Jung).
- Report: temperature-rise ratios, center-Zr drop from 5 % to 50 % (source difference approximately 0.065), center $\phi$, Baseline zone boundaries and their source differences. Plot all three sodium cases together.
- Sanity: $P_c=1$ when $P_{\mathrm{Na}}=0$, and $P_c>1$ everywhere because $k_{\mathrm{Na}}>k_0$ ($k_{\mathrm{Na}}/k_0\approx2$ at 900 K). This step also confirms the Eq. 31 reading of §4.2.

#### Step 2.5: DP-11 and Part 2 closure

- Change: DP-11 conditions of §4.1; $t_{\mathrm{end}}$ scaled by the burnup ratio at the same burnup rate per unit power (an assumption); Jung gives no separate DP-11 initial state, so the DP-81 one is used.
- Key data (Jung Fig. 4): Zone I Zr ≈ 0.50–0.53 for $r/r_0<0.5$; zone boundaries at $r/r_0\approx0.52$ and ≈ 0.72; bathtub Zr ≈ 0.02 at $r/r_0\approx0.58$–0.70; Zone III Zr ≈ 0.20 at $r/r_0\approx0.73$–0.88; $\eta_\alpha\to1$ at the surface. PIE: Zone I ≈ 0.48, Zone III ≈ 0.20.
- Report: zone boundaries, Zone I Zr, differences from the paper and PIE, and the complete DP-11 profiles.
- Closure: convergence on the Baseline as in Step 1.9; write `p2_jung/README.md`.

---

## 5. Part 3: Wen et al. (2022), Irradiation-Enhanced Diffusion

Goal: test Wen's central claim on the common model. Hirschhorn and Jung enhance the γ and β mobilities by fitted factors of 9.981 and 2.722. Wen proposes that irradiation-produced vacancies supply this enhancement physically.

### 5.1 Model change

Starting from the Step 2.4 Baseline, the two mobility modifiers are set back to 1 ($s_\beta=s_{D,\beta}=1$; the heat-of-transport modifiers stay), and the chemical mobility is multiplied by Wen's factor (Wen Eqs. 21, 23, 24):

$$

M_c^{I}=\xi(T)\,M_c,
\qquad
\xi(T)=1+\frac{C_v^r}{C_v^e(T)},
\qquad
C_v^e=A_v\exp\left(-\frac{E_v^f}{k_BT}\right),
\qquad
E_v^f=1.20\ \mathrm{eV},\quad A_v=1,\quad C_v^r=7.04\times10^{-7}.

$$

The run uses the real irradiation time (284 EFPD for DP-81). State the duration used in the Part 2 reference beside this comparison, so any time assumption is distinct from the effect of $\xi$.

### 5.2 Paper issues and decisions

| Item | Printed | Note | Decision |
| --- | --- | --- | --- |
| What $\xi$ multiplies | $M_c$ only (Eq. 24) | a vacancy mechanism would scale the atomic mobilities and hence $M_T$ too; applying $\xi$ to $M_c$ alone lowers the ratio $M_T/M_c$ by $\xi$ | as printed |
| $C_v^r$ | $7.04\times10^{-7}$, computed for 30 kW/m and ≈ 1000 K | DP-81 ran at 24 kW/m, DP-11 at 25 kW/m | constant, as printed |
| Wen's other ingredients | α/β mobilities without $c_{\alpha\beta}$, unreported γ prefactor, all-positive heats of transport, $L(T,c_\gamma)$, $\kappa_c\sim10^{-9}$, 1.3×10⁵ s explicit run | Hirschhorn 2019 and 2020 show the results are insensitive to $L$ once the process is diffusion-controlled | not adopted: Part 3 changes only the enhancement |

### 5.3 Steps

#### Step 3.1: $\xi(T)$ in place of the fitted enhancement (DP-81)

- Adds: §5.1. Nothing else changes.
- Key data: the DP-81 PIE (as in Step 2.4); Wen Fig. 3 as the paper's own result with irradiation enhancement (γ zone Zr ≈ 0.47–0.49 up to ≈ 800 µm, Zr well ≈ 0.07 at ≈ 1100–1450 µm, γ+α zone ≈ 0.22–0.29); the Step 2.4 Baseline as the fitted-enhancement reference.
- Expected: $\xi\approx4.69$ at 900 K, 3.07 at 935 K and 1.93 at 988 K, so the enhancement in the γ zone (≈ 2) is well below the fitted 9.981 and in the β zone (≈ 3) close to the fitted 2.722. Hirschhorn's sensitivity study (Fig. 10) shows that γ mobility at the low end of its range gives an almost unredistributed profile, so a weaker Zone I is expected.
- Report: the full profiles for this case, Wen's figure, PIE and Step 2.4, with γ-zone Zr, bathtub depth, zone boundaries and differences. Report each $L_2$ error using the same domain and normalization, without a ratio threshold or a binary verdict on Wen's claim.
- Sanity: $C_v^r=0$ gives $\xi=1$ and reproduces the unenhanced model (the analogue of Wen Fig. 2 and Hirschhorn Fig. 3).

#### Step 3.2: DP-11 with $\xi(T)$ and Part 3 closure

- Change: DP-11 conditions (real time ≈ 583 EFPD); no new physics.
- Key data: DP-11 PIE (as in Step 2.5); Step 2.5 as the fitted-enhancement reference.
- Report: the same quantities and comparison figures as Step 3.1. Write `p3_wen/README.md` describing the observed effect of $\xi$ for both pins and the limitations of the comparison.

---

## 6. Data to Digitize

Store each step's reference CSVs in that step's `reference/` directory. Keep paper/figure identification, axis calibration, units and reading uncertainty in comment headers or accompanying `methods.txt`/JSON files, preserving CSV column headers for the readers. Keep the source artwork and extraction code so the readings can be reproduced. Generated inputs, results, plots and caches stay inside the step directory. Extraction, execution, analysis and plotting programs live in `scripts/`, tests in `tests/`, with the responsibilities and ReadMe inventory specified in §2.5.

| Paper | Figure or table | Curves | Used in |
| --- | --- | --- | --- |
| Hirschhorn 2019 | Fig. 2 | phase boundaries (simplified and Quaini), optional supporting comparison | optional in 1.1 |
| Li 2010 | Complete Fig. 2a–c | Three full assessed curves versus inverse temperature, experimental symbols by literature series, calibration and uncertainty; retain the earlier two 1100 K readings | 1.2, expanded validation pending |
| Li 2010 | Fig. 5b | Muller's experimental symbols and Li's calculated composition curve; Fig. 3c–d remain a separate possible diffusivity investigation | 1.3 |
| Hirschhorn 2020 | Fig. 7; Table 1; Fig. 2 tie-line interpretation | Fitted-mobility and DICTRA-γ calculation curves; Table 1 experimental and simulated response values transcribed directly | 1.4, implemented |
| Hirschhorn 2019 | Fig. 3 | Original temperature pixels, quartic reconstruction, phase curves and markers; 612 solid-black Zr prediction coordinates with source guides/exclusions | 1.5–1.6 implemented; 1.7 planned |
| Hirschhorn 2019 | Figs. 4, 6, 7 | DP-81 final and intermediate profiles; center $T$ and Zr per burnup; optimized $\widetilde D_\gamma$, $\widetilde Q_\gamma^*$ | 1.7, 1.8 |
| Hirschhorn 2019 | Figs. 4, 5 | DP-81 and DP-11 PIE points | 1.8, 1.9, 3.1, 3.2 |
| Jung 2025 | Figs. 3b, 5a–d, 6a–d, 4 | $c$, $T$, $k$, $\phi$ for all cases; DP-81 and DP-11 PIE points | 2.1–2.5, 3.1 |
| Wen 2022 | Fig. 3 | $c(r)$, $\phi(r)$ with irradiation enhancement | 3.1 |

Each step's analysis script reads its profile CSV or Exodus output and matching reference CSVs, and produces the numerical table (source value, simulation value, units and differences) for `ReadMe.md`. A separate plotting script reads those saved tables and draws the complete comparison figure; it does not rerun extraction or simulation. Report extraction uncertainty separately from residuals and do not turn it into an acceptance threshold. Steps 1.3 and 1.4 implement their respective Boltzmann–Matano analyses; Step 1.4 additionally applies the paper's phase-specific effective-diffusivity averaging and excludes the diffuse interface. Source-curve readings are identified separately from experimental measurements.

---

## 7. References and Files

Papers (in `palm/doc/`):

| File | Reference | Role |
| --- | --- | --- |
| `paper_Hirschhorn_2019` | Hirschhorn, Tonks, Aitkaliyeva, Adkins, J. Nucl. Mater. 523 (2019) 143–156 | Part 1 |
| `paper_Li_2010` | Li et al., J. Nucl. Mater. 407 (2010) 220–227 | γ atomic mobilities; Step 1.3 |
| `paper_Hirschhorn_2020` | Hirschhorn et al., J. Nucl. Mater. 529 (2020) 151929 | Step 1.4 |
| `paper_Quaini_2018` | Quaini et al., J. Nucl. Mater. 501 (2018) 104–131 | full U–Zr CALPHAD energies (Steps 1.1, 1.3, 1.4) |
| `paper_Kim_2014` | Kim, Cho, Sohn, J. Nucl. Mater. 445 (2014) 272–280 | fresh-fuel conductivity (Step 1.7) |
| `paper_Galloway_2015` | Galloway et al., Nucl. Eng. Des. 286 (2015) 1–17 | power profile; sign convention of the heats of transport |
| `paper_Jung_2025` | Jung, Kim, Chang, Ann. Nucl. Energy 224 (2025) 111679 | Part 2 |
| `paper_Wen_2022` | Wen, Liu, Yun, Qian, Front. Mater. 9 (2022) 950785 | Part 3 |
| `paper_Mohanty_2011` | Mohanty, Bush, Okuniewski, Sohn, J. Nucl. Mater. 414 (2011) 211–216 | source of the γ thermal-mobility form and heats of transport; not reproduced |

The original Dinsdale article, Calphad 15 (1991) 317–425, and Hofman et al., J. Nucl. Mater. 227 (1996) 277, are not stored in `palm/doc/`. Appendix A's immediate numerical source is the official Thermo-Calc PURE5 archive, downloaded and retained in `doc/unary_audit/`; it identifies itself as PURE5.1 (June 2010). Hofman's PIE data remain cited through Hirschhorn and Jung.

Code:

- `palm/include/kernels/ADThermalMigration.h`, `palm/src/kernels/ADThermalMigration.C`, `palm/test/tests/kernels/ad_thermal_migration/`
- `palm/problem/uzr/p1_mohanty/step1_1_kernel_swap/` and `palm/problem/uzr/s1_mohanty/` (archived)
- MOOSE references: `moose/modules/phase_field/test/tests/KKS_system/kks_example_split.i` (KKS split form), `moose/modules/heat_transfer/test/tests/code_verification/cylindrical_test_no1.i` (1-D RZ heat conduction)

Not covered by this plan: two-dimensional $r$–$z$ geometry, U–Pu–Zr, and any physics not contained in the papers.

---

## Appendix A: SGTE Unary Functions Used (J/mol)

These are pure-element Gibbs energies relative to the same element's standard-element-reference enthalpy at 298.15 K, not relative to the stable phase's Gibbs energy at the current temperature. Here $T$ is the numerical temperature in kelvin and $\ln$ denotes the natural logarithm. The intervals below are polynomial definition intervals, including metastable extensions; they are not phase-stability intervals. Quaini explicitly adopts this SGTE/HSER convention in §4.1, p. 112. [Source: Quaini 2018](paper_Quaini_2018#page=9).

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

The archive stores beta-U directly as a phase parameter; `GTETUU` is the name used by Quaini, Appendix D, p. 124, rather than a `FUNCT` entry in this particular archive. The Zr functions have additional branches above 2128 K, omitted because the current implementation is restricted to $298.15\le T<2128$. Do not extrapolate the listed Zr polynomials above their upper limit. Sources: [A-F], [A-P], [Quaini 2018, Appendix D](paper_Quaini_2018#page=21).

**Audit findings and corrections (2026-10-28):**

- All eight polynomial expressions match the official database; no coefficient in the table or completed-step material code required changing. The bcc-Zr lower limit was corrected from 130 K to **298.15 K** to match this archive. The hcp-Zr lower limit remains 130 K.
- **941.5 K is a beta-U polynomial breakpoint, not an exact alpha/beta equilibrium temperature.** At 941.5 K, $G^{\beta\text{-U}}-G^{\alpha\text{-U}}=1.55559\,\mathrm{J/mol}$. Solving for equal energies gives approximately **942.025 K** for alpha/beta U, **1048.987 K** for beta/gamma U and **1138.997 K** for alpha/beta Zr. The previous exact-equality claim was incorrect.
- The piecewise U functions are continuous to coefficient-rounding precision: absolute jumps are 0.000179, 0.000561 and 0.000517 J/mol for alpha, beta and gamma, respectively. Continuity is a useful check, not a substitute for source verification.
- The previous claim that the alpha-U branches differ by less than 1 J/mol over 900–1020 K was incorrect. Their maximum difference is approximately **2.290 J/mol at 1020 K**. Use the stated branch change at 955 K; do not extend the low-temperature branch on the basis of that claim.

These numerical checks are reproducible with `conda run --no-capture-output -n moose python -B doc/unary_audit/check_unary.py` from the PALM root. The [audit results](unary_audit/audit_results.json) include all three energy crossings, branch jumps and source-file SHA-256 hashes. The [56 comparisons](unary_audit/coefficient_checks.csv) check Appendix A and the Step 1.1 Python/MOOSE expressions against direct evaluation of the downloaded database; all pass. No simulation result or fitted parameter was changed by this audit.

**Why Jung's appendix is not the coefficient source:** its printed Eqs. A.1–A.3 omit the multiplying $T$ in the logarithmic term; A.3 prints 4474.461 rather than the bcc value −525.539 and $-9.792\times10^{-9}T^3$ rather than $-9.729\times10^{-9}T^3$; A.4 equates hcp and bcc Zr energies, whereas SGTE gives distinct functions. Thus the bcc cubic coefficient already used here is correct, and Jung's A.3 is not exactly the SGTE bcc expression plus 5000 J/mol. Jung also labels the Dinsdale reference as 2020, but the cited DOI and SGTE's bibliography identify the article as **1991**. [Sources: Jung 2025, appendix and references, p. 9](paper_Jung_2025#page=9), [official SGTE database page](https://www.sgte.net/en/free-pure-elements-database), [A-F].
