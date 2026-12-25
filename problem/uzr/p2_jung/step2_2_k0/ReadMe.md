# Step 2.2 — DP-81 dense alloy without porosity or sodium

**We could not reproduce the red zero-porosity profiles in Jung’s Fig. 5.** At the paper’s own center composition and temperature, the printed dense-alloy law gives **29.74 W/(m·K)**. Fig. 5c gives **39.99 W/(m·K)**. In the coupled run the center reaches 957.52 K, 14.12 K above Fig. 5b.

**What we could establish.** The conductivity curve in Fig. 5c explains the temperature curve in Fig. 5b. The dry equation in the paper cannot produce that conductivity over most of the plotted radius, even if we change the Zr distribution. [The independent heat calculation](#which-conductivity-explains-the-temperature) shows where the temperature discrepancy enters. [Three additional coupled runs](#what-changes-the-redistribution) show which inputs affect the Zr profile.

**What remains unknown.** We could not determine which material expression, sodium history or other implementation detail produced the red curve. The reasons for the remaining composition and phase differences are also unresolved. The results below describe the dry PALM control with documented assumptions.

[Main input](step2_2.i) · [Discrepancy investigation](results/review/diagnosis.pdf) · [Figure in PDF](results/comparison.pdf) · [Final profiles](results/final_profile.csv) · [Numerical summary](results/summary.json) · [Reproduction commands](#7-script-reference)

![Final Zr atom fraction, temperature, conductivity and gamma fraction in PALM and Jung’s zero-porosity prediction](results/comparison.png)

Blue shows the calculation. Dashed red shows Jung’s zero-porosity prediction. The squares are post-irradiation examination (PIE) measurements. The gray band marks the interval where the red conductivity exceeds the plot ceiling.

## 1. What changes from Step 2.1

[Step 2.1](../step2_1_heat/ReadMe.md) prescribed the conductivity from Fig. 5c and obtained 943.41 K at the center for zero porosity. [Step 2.2 of the project plan](../../../../doc/Plan_v1.md#step-22--dense-alloy-without-porosity-or-sodium) asks where that conductivity comes from. We use three calculations to separate the questions.

| Calculation | Given | What we learn |
|---|---|---|
| Heat at uniform composition | Initial Zr atom fraction and either endpoint power | Does the nonlinear heat solve agree with an independent integral? |
| Conductivity at a fixed published state | Jung’s red composition and temperature curves | What conductivity do the printed coefficients give at the same states? |
| Coupled redistribution | Fresh fuel, power history, boundary conditions and material laws | How do composition, temperature, conductivity and phase fraction evolve together? |

The source profiles enter the independent material and heat diagnostics and the final comparisons. The coupled run starts from fresh fuel. It supplies the dry control for subsequent porosity and sodium calculations. Initial fields, surface temperature and power also change from [Step 1.8](../../p1_hirschhorn/step1_8_dp81/ReadMe.md), so a difference from that step combines several effects.

## 2. Model and parameter sources

The main source is [Jung et al. (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*, Annals of Nuclear Energy 224, 111679](../../../../doc/paper_Jung_2025). Page numbers below refer to this PDF unless another paper is named. We follow [the plan’s interpretations of Jung’s equations and conditions](../../../../doc/Plan_v1.md#42-jung-source-interpretations).

### Heat generation and conductivity

| Physical quantity | Symbol | Value | Source |
|---|---|---|---|
| Fuel radius | $R$ | 0.00217 m | [Jung, Section 3, p. 5](../../../../doc/paper_Jung_2025#page=5), one axisymmetric radial line |
| Normalized radius | $u$ | $r/R$ | Fig. 5, center 0 to surface 1 |
| Surface temperature | $T_s$ | 900 K | Jung, Section 3, DP-81 |
| Fresh linear heat generation rate | $q'_0$ | 24000 W/m | Jung, Section 3 |
| Final local burnup fraction | $B_{\mathrm{end}}$ | 0.036 | Jung, Section 3 and Eq. (36) |
| Duration | $t_{\mathrm{end}}$ | 24537600 s, 284 effective full-power days | PALM assumption based on the experimental duration to peak burnup cited by Jung on p. 5 |
| Initial Zr atom fraction | $c_0$ | 0.23 | [Jung, Section 4, p. 6](../../../../doc/paper_Jung_2025#page=6), text value |
| Porosity and sodium infiltration level | $P,\ p$ | Both zero throughout | Step 2.2 dry control |
| U and Zr molar masses | $M_U,\ M_{\mathrm{Zr}}$ | 238.02891 and 91.224 g/mol | [Project plan, Section 4.1](../../../../doc/Plan_v1.md#41-jung-conductivity-porosity-and-sodium-formulas) |

Jung describes a shorter simulation on p. 6 and gives no duration for it. The adopted time fixes how long diffusion acts. Burnup $B$ increases linearly. Eq. (36) reduces power once, from 24000 to 23136 W/m, over the fixed disk area. The source is spatially uniform. With no complete transient thermal properties available, we use the quasi-steady form of Eq. (25) at each time.

$$

B(t)=B_{\mathrm{end}}\frac{t}{t_{\mathrm{end}}},\qquad
\dot q=\frac{q'_0(1-B)}{\pi R^2},\qquad
\frac{1}{r}\frac{\partial}{\partial r}\left(r k_0\frac{\partial T}{\partial r}\right)+\dot q=0,
\qquad T_r(0)=0,\quad T(R)=T_s.

$$

[Equations (27)–(30) and (34)–(35), p. 5](../../../../doc/paper_Jung_2025#page=5) require the local **total** Zr atom fraction $c$ converted to mass fraction $x$. Normalizing the amounts $W_i/M_i$ from Eq. (35) and solving for the Zr mass fraction gives the first line below. This resolves the dimensional ambiguity of Eq. (34). We use zero Pu and $T$ in kelvin. The coefficient indices shift by one between Eqs. (27) and (28)–(30), so their units determine the powers of temperature.

$$

\begin{aligned}
x=W_{\mathrm{Zr}}&=\frac{cM_{\mathrm{Zr}}}{cM_{\mathrm{Zr}}+(1-c)M_U},\\
k_0(T,c)&=a_1+a_2 T+a_3 T^2,\\
a_1&=17.5\,\frac{1-2.23x}{1+1.61x},\qquad
a_2=0.0154\,\frac{1+0.061x}{1+1.61x},\qquad
a_3=9.38\times10^{-6}.
\end{aligned}

$$

Units for the three coefficients are W/(m·K), W/(m·K²) and W/(m·K³). At $c_0=0.23$, $x=0.102718$. [Heat parameters](inputs/heat_parameters.i) supply the constants. [Heat materials](inputs/heat_materials.i) supply `k` and `qdot` to both heat kernels. This replaces the Part 1 alloy correlation, conductivity burnup factor and composition-dependent power.

### Phase evolution and transport

The gamma phase field $\phi=\eta_\gamma$ is the quantity in Fig. 5d. The Kim–Kim–Suzuki (KKS) model uses a separate interpolation $h$. The two phase compositions share a diffusion potential $w$ in J/m³. For $i=\alpha\beta,\gamma$, the prime denotes a derivative of the energy density $f_i$ with respect to its phase composition.

$$

h=\phi^3(6\phi^2-15\phi+10),\qquad
c=(1-h)c_{\alpha\beta}+h c_\gamma,\qquad
f'_{\alpha\beta}=f'_\gamma=w.

$$

In [`step2_2.i`](step2_2.i), the two energy materials feed the KKS constraints and Allen–Cahn kernels. The phase equation uses the Part 1 barrier $g=\phi^2(1-\phi)^2$ to give zero slope at both pure phases. The printed Eq. (8) has a nonzero slope at $\phi=1$. [Transport parameters](inputs/parameters.i) and [mobility formulas](inputs/kinetics.i) give the chemical and thermal fluxes. The three kernels on `w` conserve total Zr. With outward flux positive,

$$

J_r=-M_c\,\frac{\partial w}{\partial r}+\frac{M_T}{T}\,\frac{\partial T}{\partial r},\qquad
\frac{\partial c}{\partial t}=-\frac{1}{r}\frac{\partial(r J_r)}{\partial r}.

$$

Both ends have zero total Zr flux and zero normal phase gradient. Only the surface temperature needs an explicit boundary block.

| Physical quantity | Symbol | Value or model | Source |
|---|---|---|---|
| Energy densities | $f_i$ | $f_{\mathrm{m},i}/V_m$ | [Jung, Eqs. (23)–(24), p. 3](../../../../doc/paper_Jung_2025#page=3), simplified Part 1 energies with [SGTE unary functions](../../../../doc/Plan_v1.md#appendix-a-sgte-unary-functions-jmol) |
| Gas constant and molar volume | $R_g,\ V_m$ | 8.31446261815324 J/(mol·K) and 0.00001249 m³/mol | Part 1 gas constant and [Jung, Table 2, p. 3](../../../../doc/paper_Jung_2025#page=3) |
| Gamma mixing temperature | $T_{\mathrm{ref}}$ | 1010 K | Eq. (24), local temperature in unary energies and alpha/beta mixing |
| Interface width and energy | $l,\ \sigma$ | 500 µm and 0.5 J/m² | Jung, Table 2 |
| Gradient and barrier coefficients | $\kappa,\ W$ | $3l\sigma=0.00075\,\mathrm{J/m},\quad 6\sigma/l=6000\,\mathrm{J/m^3}$ | Jung, Eq. (12) |
| Phase mobility | $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Jung, Table 2 |
| Alpha diffusivity prefactor, activation energy and heat of transport | $D_0^\alpha,\ E_\alpha,\ Q_\alpha^*$ | 2.0e−7 m²/s, 170000 and 200000 J/mol | [Jung, Table 3, p. 4](../../../../doc/paper_Jung_2025#page=4) |
| Beta diffusivity prefactor, activation energy and heat of transport | $D_0^\beta,\ E_\beta,\ Q_\beta^*$ | 5.7e−5 m²/s, 180000 and 450000 J/mol | Jung, Table 3 |
| Gamma atomic mobilities | $\beta_U,\ \beta_{\mathrm{Zr}}$ | Functions of gamma composition and temperature | [Li et al. (2010), Table 2](../../../../doc/paper_Li_2010), [Step 1.2 implementation](../../p1_hirschhorn/step1_2_gamma_kinetics/ReadMe.md) |
| Gamma transport heats, U and Zr | $Q_U^*,\ Q_{\mathrm{Zr}}^*$ | +15060 and −105400 J/mol | [Mohanty et al. (2011), Eq. (3)](../../../../doc/paper_Mohanty_2011), Part 1 rounded values and species subtraction |
| Beta diffusivity and gamma atomic mobility multipliers | $s_{D,\beta},\ s_\gamma$ | 2.722 and 9.981 | [Hirschhorn et al. (2019), Table 2, p. 7](../../../../doc/paper_Hirschhorn_2019#page=7) |
| Further beta and gamma thermal multipliers | $s_{Q,\beta},\ s_{Q,\gamma}$ | 0.617 and 1.395 | Same table, alpha unchanged |
| Mixed chemical mobility divisor | $f_M$ | 5 | [Step 1.8 simplified-energy correction](../../p1_hirschhorn/step1_8_dp81/ReadMe.md), applied once |

Jung cites optimized mobilities but gives only the activation energies 128000 and 195000 J/mol in [Eqs. (19)–(20), p. 3](../../../../doc/paper_Jung_2025#page=3), with no numerical gamma prefactors in Table 3. We retain the Part 1 composition dependence, apply 9.981 to both gamma atomic mobilities in both fluxes and keep the Part 1 heat signs. In particular, Eq. (18) prints a sum of species terms, while PALM uses $\beta_U Q_U^*-\beta_{\mathrm{Zr}}Q_{\mathrm{Zr}}^*$. These are modeling choices. No parameter was fitted to Fig. 5.

## 3. Fig. 3a and the two initial temperatures

![Initial Zr and phase fractions and the change from linear temperature to the fresh heat solution](results/initial_comparison.png)

1. **Reconstruct [Fig. 3a, p. 6](../../../../doc/paper_Jung_2025#page=6).** Save the [prescribed fields](results/paper_initial.csv) using $c_0=0.23$, $\phi_0=0.5-0.1u$ and $T_{\mathrm{lin}}=990-90u$ in kelvin. For the phase split, the Part 1 switch places beta on the hot side as drawn in Fig. 3a. Jung’s printed Eqs. (3)–(4) reverse that ordering. Eq. (33), cited in the initialization paragraph, describes porosity.
2. **Equilibrate the fresh temperature.** Hold $c_0$ and $\phi_0$ fixed. Use the linear temperature as the starting guess in [`heat_check.i`](inputs/heat_check.i) at zero burnup. The center changes from 990 K to 959.58513 K. The surface stays at 900 K.
3. **Initialize KKS at that temperature.** Solve the partition and equal-potential equations at each node. [`initial_conditions.csv`](results/initial_conditions.csv) carries all six unknowns into `[Functions]` and `[ICs]`. Reading this file keeps the nonlinear heat solution and both phase compositions consistent while preserving the prescribed gamma field.

The phase fractions shown in the initial comparison use the linear temperature. The midpoint and scale of the switch are 935.15 K and 2 K.

$$

s_\beta(T)=\frac{1+\tanh((T-935.15)/2)}{2},\qquad
\eta_\alpha=(1-s_\beta)(1-\phi),\qquad
\eta_\beta=s_\beta(1-\phi).

$$

The [plotted Zr line](reference/fig3a_c.csv) is 0.225019, whereas the text specifies 0.23. Nominal 10 wt.% Zr converts to 0.224758 atom fraction. The initial alpha/beta crossing is at $u=0.60944$ from the linear guess and 0.61051 in Fig. 3a. It moves to 0.64576 after thermal equilibration. The [initial comparisons](results/verification.json) give radial RMS differences of 0.002658 for alpha, 0.002665 for beta and 0.00000937 for gamma over $0\le u\le0.998976$.

## 4. Investigating the discrepancy

### Uniform composition

For constant $c=c_0$, integrate the radial heat equation once to get $-k_0 T_r=\dot q\,r/2$. Integrating again from the surface gives a scalar equation at each radius. Bisection inverts its increasing left side.

$$

\int_{T_s}^{T(r)} k_0(\tau,c_0)\,\mathrm d\tau
=a_1(T-T_s)+\frac{a_2}{2}(T^2-T_s^2)+\frac{a_3}{3}(T^3-T_s^3)
=\frac{\dot q}{4}(R^2-r^2).

$$

| Frozen case | Power (W/m) | Integral center (K) | PALM center, 1000 elements (K) | Largest absolute difference, 1000 / 2000 elements (K) |
|---|---:|---:|---:|---:|
| [Fresh](results/heat_checks/fresh_comparison.csv) | 24000 | 959.585041 | 959.585127 | 0.0000862 / 0.0000232 |
| [Final power](results/heat_checks/end_comparison.csv) | 23136 | 957.497851 | 957.497934 | 0.0000832 / 0.0000224 |

[Uniform-composition profiles and residuals](results/heat_checks/comparison.png) · [Both meshes](results/verification.json)

### Conductivity using Jung’s own composition and temperature

![Dense-alloy conductivity and the separate sodium probe at the published composition and temperature](results/fixed_state_comparison.png)

At the center, [Fig. 5a](reference/fig5a_zero_porosity.csv) gives $c=0.309403$ and [Fig. 5b](reference/fig5b_zero_porosity.csv) gives $T=943.399\,\mathrm K$. Thus $x=0.146542$ and $k_0=29.7405\,\mathrm{W/(m\,K)}$. The [first Fig. 5c ordinate](reference/fig5c_zero_porosity.csv) is 0.0399883 W/(mm·K), or 39.9883 W/(m·K). The signed center difference is −10.2478 W/(m·K). The radial RMS difference is 10.4174 W/(m·K).

Jung leaves the sodium history of the constant-porosity series unspecified. For context only, [Eqs. (31)–(32), p. 5](../../../../doc/paper_Jung_2025#page=5) with zero porosity and 5% infiltration give 30.6598 W/(m·K) at this same center. Only the sodium equation uses degrees Celsius. This calculation is recorded in the [fixed-state table](results/fixed_state_comparison.csv).

$$

\theta=T-273.15,\qquad
\lambda=\frac{93-0.0581\theta+1.173\times10^{-5}\theta^2}{k_0},\qquad
k_{\mathrm{trial}}=k_0\left(1-3(0.05)\frac{1-\lambda}{1.163+1.837\lambda}\right).

$$

### Can the dry equation reach Fig. 5c?

![The published conductivity compared with the dry upper bound, and two independent temperature reconstructions](results/review/diagnosis.png)

**Check the code independently of plotting.** The coupled output contains nodal `c` and `T`. The analysis evaluates conductivity at those nodes in Python. To check the actual solver property, [`material_check.i`](inputs/material_check.i) includes the same heat materials as the coupled deck, sets a uniform state and reads `k` directly with `ADElementAverageMaterialProperty`. No differential equations are solved. At [the published center](results/review/materials/published_center/probe.csv), MOOSE returns 29.74049846 W/(m·K) and 23136 W/m. At 900 K it returns 31.14238 for $c=0.23$ and 38.95780 W/(m·K) for $c=0$. All three values agree with the Python calculation to roundoff. The [*Metallic Fuels Handbook*, Section C.1.1, Eq. (1), PDF p. 91](https://publications.anl.gov/anlpubs/2019/04/151709.pdf#page=91) independently gives the same coefficients, Zr weight fraction convention and kelvin temperature.

**Check all possible compositions.** Subtracting the printed polynomial from its value at zero Zr gives

$$

k_0(T,0)-k_0(T,c)
=\frac{x}{1+1.61x}\left[17.5(2.23+1.61)+0.0154\,T(1.61-0.061)\right]\ge 0.

$$

Here $x$ denotes the mass fraction in the coefficients. For any physical $x$ at these temperatures, the zero-Zr value is an upper bound on this correlation. At $u=0.5$, Fig. 5b gives about 932.39 K. The bound is **40.01 W/(m·K)** and Fig. 5c gives **42.01 W/(m·K)**. The red curve exceeds the bound from approximately $u=0.0964$ to 0.9825, about **90.2% of its visible radial span**. The excess reaches 11.00 W/(m·K). The precise crossing depends on reading and interpolating the plotted lines. This bound applies to the dry equation only.

**Check alternative interpretations.** The [comparison table](results/review/constitutive_comparison.csv) keeps the published $c,T$ fixed. These substitutions apply only to the diagnostic calculation. All values in the two numerical columns are in W/(m·K).

| Interpretation | Center | Radial RMS difference from Fig. 5c |
|---|---:|---:|
| Mass fraction from normalized amounts, dry | 29.7405 | 10.4174 |
| Atom fraction inserted directly as mass fraction | 21.8504 | 17.6987 |
| Literal Eqs. (34)–(35) using the numerical molar masses in g/mol | 40.2600 | 2.4194 |
| Eq. (31) with 5% sodium | 30.6598 | 9.5020 |
| Eq. (31) with 50% sodium, the highest level in Fig. 6 | 38.9338 | 1.2916 |

The literal substitution gives $x=(c/M_U)/[1-c(1/M_{\mathrm{Zr}}-1/M_U)]$. Its apparent center agreement is misleading. The result depends on the units chosen for molar mass and misses the red conductivity by 11.02 W/(m·K) at the visible outer limit. Inverting Eq. (31) at zero porosity with the normalized mass fraction would require sodium levels varying from 54.6% to 73.2% across the profile. The paper gives no such distribution.

### Which conductivity explains the temperature?

To remove the effect of the unresolved outer annulus, start both integrations at $u_b=0.982497$ with the same **901.27045 K** interpolated from Fig. 5b. Integrate inward at the stated final power. For the second calculation, hold the Fig. 5a composition fixed and update $k_0$ at each new temperature until the maximum temperature change is below $10^{-10}\,\mathrm K$.

$$

T(u)=T(u_b)+\frac{q'}{2\pi}\int_u^{u_b}\frac{v}{k(v)}\,\mathrm dv.

$$

| Conductivity used in this independent heat calculation | Center (K) | Difference from Fig. 5b center (K) | Radial RMS (K) |
|---|---:|---:|---:|
| Fig. 5c as plotted | 943.422 | +0.023 | 0.037 |
| Printed dry law with Fig. 5a composition | 956.935 | +13.535 | 9.905 |

Both calculations use the visible interval only. Doubling the number of uniform quadrature intervals from 10000 to 20000 while retaining all source knots changes either center by less than 0.000001 K. [Temperature profiles and signed differences](results/review/temperature_comparison.csv)

A separate full-radius bound follows from $-k_0 T_r=\dot q\,r/2$. With 900 K at the surface, positive conductivity and steady uniform heating,

$$

\int_{900\,\mathrm K}^{T(0)} k_0(\tau,0)\,\mathrm d\tau
\ge \frac{23136\,\mathrm{W/m}}{4\pi}.

$$

Even the most conductive limit of the dry law requires a center temperature of at least **946.36 K**. The 943.40 K in Fig. 5b would allow at most 21632 W/m under these assumptions. The full-radius temperature bound assumes quasi-steady heat flow. The local conductivity bound above is independent of heat storage and irradiation time.

## 5. Comparison with the paper

### Source coordinates

[Fig. 3a overlay](reference/fig3a_digitization_overlay.png) · [Fig. 5 overlays](reference/fig5_digitization_overlay.png) · [Fig. 3 calibration](reference/fig3_digitization.json) · [Fig. 5 calibration](reference/fig5_digitization.json)

The supplied PDF contains usable vector paths even in Fig. 3a, which also includes an embedded image. We transform SVG vertices to page points and calibrate each axis from its first and last labeled ticks. We retain the original coordinates, transforms, dash patterns, clipping paths and units. The PNG frame offsets affect the overlays only. The first radius is set to zero within SVG roundoff of $10^{-6}$ in $u$.

[Fig. 5, p. 7](../../../../doc/paper_Jung_2025#page=7) supplies 67, 71, 81 and 56 red vertices in panels a–d. The vector paths continue through dash gaps and overlaps. In panel a, 0.30 means 30 at.% Zr. In panel c we multiply the plotted conductivity by 1000 once. We keep 13 vertices above the ceiling with `visible=0` and end the comparison at the interpolated crossing of 50 W/(m·K). We do not extend any source curve to the surface. Approximate half-stroke reading scales are 0.00235 in radius, 0.0018 in atom fraction, 0.30 K, 0.15 W/(m·K) and 0.0032 in gamma fraction.

### Coupled result at 3.6 at.% burnup

Each difference is PALM minus the red prediction. We integrate the squared difference of linear segments over the common radial interval $D$ using all knots. The fixed-state calculation adds 10001 equally spaced radii to resolve the nonlinear conversion.

$$

E_{\mathrm{RMS}}=\left(\frac{\int_D (y_{\mathrm{PALM}}-y_{\mathrm{source}})^2\,\mathrm du}{\int_D \mathrm du}\right)^{1/2}.

$$

| Quantity and signed profile | Last shared radius | Paper center | PALM center | Center difference | Radial RMS | Largest absolute difference |
|---|---:|---:|---:|---:|---:|---:|
| [Zr atom fraction](results/fig5a_comparison.csv) | 0.998982 | 0.30940 | 0.26024 | −0.04917 | 0.03497 | 0.20145 |
| [Temperature (K)](results/fig5b_comparison.csv) | 0.998982 | 943.399 | 957.518 | +14.118 | 10.532 | 14.124 |
| [Conductivity (W/(m·K))](results/fig5c_comparison.csv) | 0.982497 | 39.988 | 31.866 | −8.122 | 9.826 | 18.924 |
| [Gamma phase fraction](results/fig5d_comparison.csv) | 0.998982 | 0.51487 | 0.52371 | +0.00885 | 0.03994 | 0.26338 |

![Outer 5 percent of the radius with the maximum Zr and gamma discrepancies marked](results/surface_comparison.png)

- **Interior and surface.** The first interior Zr minimum occurs at $u=0.533$ with $c=0.22746$ in PALM and at 0.26098 with 0.24885 in Fig. 5a. Further local minima occur at 0.963 and 0.976 in PALM and 0.91101 in Fig. 5a. The simulated surface decline starts closer to the outer boundary than the red curve’s decline. The largest Zr discrepancy occurs at 0.986, about 30 µm from the surface. At the last common radius PALM gives 0.04367 and Fig. 5a gives 0.01931. The simulated surface value is 0.04078.
- **Phase boundaries.** Neither gamma curve crosses 0.75. Alpha and beta become equal at $u=0.62704$ in PALM, bracketed by 0.627 and 0.628. Applying the same 935.15 K switch to Fig. 5b gives 0.43248, bracketed by 0.4300 and 0.49299. This second position is inferred from temperature.
- **Measurements.** Jung credits Chang et al. (1994), Fig. II.2. We excluded the legend sample and checked all 138 [square centers](reference/fig5a_pie.csv) against Fig. 3a. The largest coordinate differences are 0.000033 in radius and 0.000020 in atom fraction. We count this series once. [PALM minus PIE](results/pie_comparison.csv) has a mean of −0.06649 and a pointwise RMS of 0.14093 atom fraction.

[Burnup evolution](results/evolution_profiles.png) · [Four saved profiles](results/burnup_profiles.csv) · [Chemical and thermal flux components](results/final_flux.csv)

### What changes the redistribution?

![Zr and gamma profiles for the original case and the three separate changes](results/review/sensitivities.png)

We repeated the 1000-element dry calculation three times, changing one input at a time. Each run started from fresh heat equilibrium, finished at 3.6 at.% burnup and kept the printed conductivity coefficients. The shorter run rescaled the entire burnup schedule. The last run removes the Part 1 divisor of five because [Jung’s Eq. (13), p. 3](../../../../doc/paper_Jung_2025#page=3) prints the mixed chemical mobility without that divisor. It keeps the thermal mobility expression and all other transport assumptions unchanged.

| Case | Center Zr fraction | Zr radial RMS | Center temperature (K) | Center gamma fraction | Gamma radial RMS |
|---|---:|---:|---:|---:|---:|
| Fig. 5 red prediction | 0.30940 | — | 943.40 | 0.51487 | — |
| [Main dry calculation](results/summary.json) | 0.26024 | 0.03497 | 957.52 | 0.52371 | 0.03994 |
| [Initial Zr fraction 0.225](results/review/inventory/summary.json) | 0.25283 | 0.03705 | 957.22 | 0.51364 | 0.03730 |
| [142 effective full-power days](results/review/half_time/summary.json) | 0.24425 | 0.04025 | 957.50 | 0.50475 | 0.04203 |
| [Chemical mobility divisor removed](results/review/eq13/summary.json) | 0.28939 | 0.02858 | 957.52 | 0.55866 | 0.04277 |

The first two changes lower the center Zr fraction. Removing the divisor brings the Zr profile closer to Fig. 5a but increases the gamma discrepancy in Fig. 5d. All three center temperatures remain more than 13 K above Fig. 5b. The main case retains the plan’s Part 1 convention so the heat model can be compared across steps.

**Free-energy discrepancy.** [Jung’s Appendix, p. 9](../../../../doc/paper_Jung_2025#page=9) prints $\ln T$ in A.1–A.3 where the [SGTE expressions used here](../../../../doc/Plan_v1.md#appendix-a-sgte-unary-functions-jmol) contain $T\ln T$. A.4 equates the two Zr unary functions. At the saved initial phase compositions and temperature, substituting A.1–A.4 literally into Eqs. (23)–(24) changes the center molar potential difference $V_m(f'_{\alpha\beta}-f'_\gamma)$ from approximately zero to **4666 J/mol**. This [fixed-state check](results/review/appendix_comparison.csv) shows why the choice matters for KKS partition. It cannot change conductivity at a specified $c,T$.

**What would resolve the remaining uncertainty?** The [article’s data statement, p. 9](../../../../doc/paper_Jung_2025#page=9) provides no simulation input. We could not locate the authors’ original deck or a correction identifying the missing detail. The most useful evidence would be the material expression and sodium settings used for the red run, together with the exported $c,T,k$ columns and units for Fig. 5. Recovering the redistribution history would also require the actual run duration, free-energy functions and mobility parameters. The checks above establish an inconsistency under the dry interpretation. They cannot establish which implementation or reporting choice produced it.

[All diagnostic values and solver histories](results/review/diagnosis.json) · [Conductivity check in PDF](results/review/diagnosis.pdf) · [Sensitivity curves in PDF](results/review/sensitivities.pdf)

## 6. Conservation and numerical resolution

The 1000-element run follows Jung’s mesh and adaptive implicit stepping. The plan takes linear elements, BDF2 and Newton with MUMPS from Step 1.9. Both runs reached 24537600 s and saved states at 0, 6816000, 10224000 and 24537600 s, corresponding to 0, 1, 1.5 and 3.6 at.% burnup.

| Run | Initial step / cap (s) | Accepted steps / retries | Largest mean Zr drift | Range of gamma fraction | Conductivity range (W/(m·K)) |
|---|---:|---:|---:|---:|---:|
| [1000 elements](results/summary.json) | 10 / 100000 | 279 / 0 | 1.64e−15 | 0.17125–0.52371 | 30.951–37.572 |
| [2000 elements](results/refinement/summary.json) | 5 / 50000 | 525 / 0 | 1.50e−15 | 0.17176–0.52371 | 30.965–37.565 |

**Inventory.** The cylindrical mean is $\bar c=2\int_0^1 u\,c\,\mathrm du$. It remains 0.23 to the precision shown. The Fig. 5a integral through $u=0.998982$ contributes 0.225032 over 99.7965% of the area. Normalizing by that area gives 0.225491. Even assigning pure Zr to the unresolved annulus gives a mean of at most 0.22707 from these digitized values. That estimate treats the visible line as exact and excludes reading uncertainty. A closed-domain calculation conserves its starting inventory. Changing the redistribution rate alone cannot change that mean.

**Heat.** The final integrated source is 23136 W/m on both meshes. Outward power from the last element’s temperature slope is 23152.27 and 23137.76 W/m. The finite-element reaction at the prescribed surface includes the source in the boundary element. Its largest deviation from the prescribed power over time is 4.72e−7 and 7.41e−8 W/m, respectively. [Heat balance](results/heat_balance.csv) keeps these two diagnostics separate.

**Phase and KKS constraints.** [Saved extrema](results/thermal_history.csv) show positive conductivity, phase compositions inside the logarithm domain and no phase overshoot. Two-point Gauss integration with cylindrical weights gives final maximum weak residuals of 6.80e−16 for partition, 1.01e−14 for potential equality and 8.72e−15 for the definition of `w` on the main mesh. We divide by nodal volume and additionally by $R_gT/V_m$ for potentials. Direct nodal differences are 0.000221 in partition and 0.02250 J/mol in potential equality. The solver enforces the integrated equations.

**Paired refinement.** [Refined minus main](results/refinement_comparison.png) includes both mesh and time-step changes. Maximum absolute differences are 0.000411 in Zr fraction, 0.000229 K, 0.01398 W/(m·K) and 0.001026 in gamma fraction. All four occur at $u\ge0.9935$. [Differences by radius](results/refinement_comparison.csv) · [Refinement summary](results/refinement_comparison.json) · [Refined comparison](results/refinement/comparison.png)

## 7. Script reference

Run from `palm/problem/uzr/p2_jung/step2_2_k0`. The `analysis` environment uses Python 3.11, NumPy 2.4.6, Pillow 12.3.0 and Matplotlib 3.11.1. Extraction uses Poppler `pdftocairo` 22.02.0 and the local Jung PDF. The `moose` environment needs Python, NumPy and the built `../../../../palm-opt` with phase field, heat transfer, `ADThermalMigration` and MUMPS. The runs used MOOSE revision `832d6f35e1` and PETSc 3.23.0. Keep the Part 1 tree available for flux diagnostics and tests.

### Complete workflow

The following sequence checks the two frozen states and the published profiles before coupling, then adds the separate diagnostic cases. Saved reference files allow the first command to be skipped. The full runner refreshes the heat solves as part of preparation. For a single execution of each solve, omit the entire `run.py --checks-only` line and move `checks.py` directly after the full run. The commands replace corresponding generated files within this step.

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py > reference/extraction.log
conda run --no-capture-output -n moose python -B scripts/run.py --checks-only > results/heat_execution.log
conda run --no-capture-output -n analysis python -B scripts/checks.py > results/checks.log
conda run --no-capture-output -n moose python -B scripts/run.py > results/execution.log
conda run --no-capture-output -n analysis python -B scripts/analyze.py > results/analysis.log
conda run --no-capture-output -n moose python -B scripts/run.py --case review > results/review_execution.log
conda run --no-capture-output -n analysis python -B scripts/analyze.py --review > results/review_analysis.log
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v > results/tests.log 2>&1
conda run --no-capture-output -n analysis python -B scripts/plot.py > results/plot.log
```

The main run writes to `results/` and the refined run to `results/refinement/`. The `review` commands keep the material probes and additional coupled runs in `results/review/`. Each coupled run uses `heat_checks/` for the two uniform-composition solves. Raw `dense_profile_*.csv`, logs and Exodus output stay locally. To check the main input after initialization, run `conda run --no-capture-output -n moose ../../../../palm-opt -i step2_2.i --check-input --color off`. Regenerating the coupled analysis requires these profiles and `dense.log`. The saved comparison tables suffice for plotting. `-B` suppresses bytecode, and Matplotlib stores its cache under `.cache/`.

| File | Purpose, inputs and outputs | Invocation or API |
|---|---|---|
| `scripts/digitize.py` | Reads PDF pp. 6–7 and writes two SVG pages, five PNG crops, nine coordinate CSVs and two calibration JSON files in `reference/`. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py` |
| `scripts/heat.py` | Shared paths, case controls, probe states, table I/O, mass conversion, `conductivity(c,t)` and `homogeneous_profile(r,b)`. Imported throughout the workflow and tests. Standalone mode prints both integral center temperatures without writing. | `conda run --no-capture-output -n analysis python -B scripts/heat.py` |
| `scripts/thermodynamics.py` | `run.py` calls `prepare(case)` after the fresh heat solve. Reads `fresh_profile_0001.csv` and writes `paper_initial.csv`, `initial_conditions.csv` and `initialization.json`. Analysis and tests reuse the phase, energy and partition functions. | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py --case main` selects the default. Use `--case refinement` for 2000 elements or select `inventory`, `half_time` or `eq13` with `--case` after the corresponding fresh solve. |
| `scripts/run.py` | Runs `inputs/heat_check.i` at both powers. For a full run, prepares the fields and executes `step2_2.i`. Writes solver CSVs, logs, command records, coupled Exodus output, `case.json` and `execution.json` with hashes. | `conda run --no-capture-output -n moose python -B scripts/run.py --case both` runs both meshes by default. Choose `--case main` or `--case refinement` for one. Use `--case review` for the three no-solve probes and three sensitivity runs. Select `--case materials` for just the probes or use `--case inventory`, `--case half_time` or `--case eq13` for a single sensitivity. Add `--checks-only` for frozen heat only, except with `materials`. |
| `scripts/checks.py` | Reads both meshes’ frozen outputs and saved references. Writes heat integral comparisons, initial comparisons, `fixed_state_comparison.csv` and `verification.json`. | `conda run --no-capture-output -n analysis python -B scripts/checks.py` |
| `scripts/comparison.py` | Library for `checks.py`, `analyze.py`, `review.py`, `plot.py` and tests. Validates source hashes, clips visible data, integrates profiles and locates crossings. `compare` writes the requested signed comparison CSV. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from comparison import curve; print(curve('c')[0])"` |
| `scripts/diagnostics.py` | Library for `analyze.py` and tests. Reads and verifies solver records, histories, logs and profiles. Returns snapshots and reconstructed heat and KKS residuals without writing files. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import completed; print(completed('main')[2])"` |
| `scripts/kinetics.py` | Library for `analyze.py` and tests. Reads the [Step 1.2 mobility module](../../p1_hirschhorn/step1_2_gamma_kinetics/scripts/gamma_mobilities.py). `evaluate` returns local mobilities and `flux_table(data)` returns chemical and thermal fluxes at two Gauss points per element. The `chemical_divisor` argument defaults to 5 and is 1 for `eq13`. No files written. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.4,.5,950))"` |
| `scripts/analyze.py` | Reads both completed coupled runs and reference CSVs. Writes histories, heat balances, checkpoint and final profiles, final fluxes, prediction and PIE residuals, summaries and paired refinement tables. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py` for the main and refined runs. Add `--review` after the main analysis and the three sensitivity runs to analyze those runs and call `review.report()`. |
| `scripts/review.py` | Library used by `analyze.py --review` and tests. `report()` reads saved material probes, initial conditions, digitized curves and case summaries. It writes `diagnosis.json`, `constitutive_comparison.csv`, `temperature_comparison.csv` and `appendix_comparison.csv` in `results/review/`. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from review import report; report()"` |
| `scripts/plot.py` | Reads stored source and analysis tables. Writes two PNG source overlays and PNG/PDF pairs for initialization, heat, fixed states, both final comparisons, surface detail, burnup evolution, refinement, the conductivity diagnosis and the three sensitivity comparisons. | `conda run --no-capture-output -n analysis python -B scripts/plot.py --reference-only` draws just the two source overlays. Use `--review-only` for the two review figures. Omit both flags for all figures. |
| `tests/test_model.py` | Fourteen tests of formulas, initialization, unchanged transport inputs, extraction, radial measures, frozen solutions, coupled histories, compiled material values, heat integration, inversions and sensitivity controls. Reads saved data and prints diagnostics without changing runs. | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v` |

To regenerate **all figures from existing tables**, run only this command.

```bash
conda run --no-capture-output -n analysis python -B scripts/plot.py
```
