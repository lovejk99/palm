# Step 2.4 — Sodium infiltration in DP-81

**How does sodium in the pores change Zr redistribution?** At 3.6 at.% burnup, increasing the sodium target from 5% to 50% lowers the calculated center temperature from 989.24 to 964.75 K and the center Zr atom fraction from 0.5035 to 0.4514. In Jung’s Fig. 6 the corresponding changes are 976.65 to 955.83 K and 0.4690 to 0.4055.

**The calculated profiles still differ from the paper.** At 5% sodium the interior Zr minimum occurs at 37.0% of the radius in PALM and 57.4% in Fig. 6a. Even with the paper’s own composition, temperature and phase fields, the printed conductivity equation gives lower values than Fig. 6c. We could not establish the exact cause. [Section 3](#3-checking-the-conductivity-before-running-the-coupled-comparison) isolates that difference. [Section 4](#4-which-profile-is-the-baseline) explains why Fig. 3b needs a separate comparison.

[Main input](step2_4.i) · [Figure in PDF](results/comparison.pdf) · [PALM table](results/response.csv) · [Source table](results/source_response.csv) · [Commands](#9-script-reference)

![DP-81 at 3.6 at.% burnup. Zr, temperature, conductivity and gamma profiles for the three sodium levels, the dry control and the measured Zr points.](results/comparison.png)

Read each color as one sodium level. Solid lines show PALM and dashed lines show Jung’s predictions. Dots show the dry phase-dependent calculation from Step 2.3. The gray squares are experimental measurements. Open [5%](results/baseline_comparison.png), [25%](results/na25/comparison.png) or [50%](results/na50/comparison.png) to see one pair at a time.

## 1. Cases and source data

The target is [Step 2.4 in the project plan](../../../../doc/Plan_v1.md#step-24--sodium-infiltration-and-the-dp-81-baseline). The primary source is [Jung, Kim and Chang (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*](../../../../doc/paper_Jung_2025), Annals of Nuclear Energy 224, 111679. The authors define their Baseline on [p. 6](../../../../doc/paper_Jung_2025#page=6). All runs start with fresh DP-81 fuel. We use the published final curves only for independent material checks and comparisons.

| Case | Fuel porosity $P$ | Sodium target $p$ | Why this calculation is needed |
|---|---|---|---|
| [Dry control](../step2_3_porosity/ReadMe.md) and `zero` | Phase-dependent | 0 | Reuse the dry state and check the new input with sodium turned off. |
| `baseline` | Phase-dependent | 0.05 | [Fig. 3b](../../../../doc/paper_Jung_2025#page=6) and the black curves in Figs. 5 and 6. Reference for every reported center change unless stated otherwise. |
| `na25` and `na50` | Phase-dependent | 0.25 and 0.50 | [Fig. 6a–d, p. 8](../../../../doc/paper_Jung_2025#page=8), blue and green curves. Isolate the effect of the target level. |
| `p10`, `p20` and `p30` | 0.10, 0.20 and 0.30 from time zero | 0.05 | [Fig. 5a–d, p. 7](../../../../doc/paper_Jung_2025#page=7). Test the alternative that the three constant-porosity runs kept the Baseline sodium setting. Pair each with its dry run. |
| [Dense control](../step2_3_porosity/results/dense/final_profile.csv) | 0 | 0 | Reuse the physical dense control. The algebraic effect of assigning sodium at zero porosity is examined in [Step 2.2](../step2_2_k0/ReadMe.md). |

We ran each of the six sodium and porosity combinations on a main and a refined mesh. Seven additional runs check the dry limit, two physical assumptions and four numerical controls. The constant-porosity sodium history and the absolute simulation duration are unspecified in the paper.

### Where the curves and squares came from

- **Figs. 5 and 6** contain vector paths. We retained the local coordinates, page transforms, line styles, clip paths and calibrated values. The first and last labeled ticks set the scale on each axis. The right frame lies beyond the last tick. For example, in Fig. 6a, page coordinates 100.6914 and 254.2305 points map to normalized radius $u=0$ and $u=1$ respectively. Vertical positions 182.4648 and 62.3320 map to Zr fractions 0 and 0.6. We retain fractions despite the axis label “at.%”. Multiply conductivity in W/(mm·K) by 1000 to obtain W/(m·K).
- **Coverage and precision.** The Fig. 6 curves end near $u=0.998982$. The red Fig. 5c path reaches the plot ceiling of 50 W/(m·K) near $u=0.982497$. The stored mask excludes the hidden tail. No curve is extended to the surface. The SVG coordinate increment is about 1/256 point. Half a typical stroke corresponds to about 0.0024 in radius, 0.0018 in Zr fraction, 0.30 K, 0.15 W/(m·K) or 0.0032 in gamma fraction. These are visual scales. Reading uncertainty grows on steep segments.
- **Fig. 3b** is an embedded JPEG. We calibrated six ticks per axis, using horizontal pixels 1041.0–1667.6 and vertical pixels 522.6–76.6 for 0–1. Colored stroke centers give the three phase fractions. For Zr we retained clear portions of the black line between squares. We leave obscured segments, vertical zone strips and the hidden part of the red trace blank. A reading uncertainty of about two pixels corresponds to 0.0032 in radius and 0.0045 in fraction, with larger errors near crossings. The extraction uses no simulated values.
- **Measurements.** The [138 square centers](reference/fig5a_pie.csv) come from post-irradiation examination (PIE), credited to Chang et al. (1994), *Integral Fast Reactor Program annual progress report, FY 1994*, Fig. II.2, as replotted by Jung. We excluded the legend square. The Fig. 6a coordinates coincide with Fig. 5a. We retain a single set and keep point scatter separate from line differences. The black vector profiles in Figs. 5 and 6 also coincide.

| Source | Original artwork | Calibration and exclusions | Check the extracted points |
|---|---|---|---|
| Fig. 3b | [Embedded image](reference/jung_fig3b.jpg) | [Pixels and visible segments](reference/fig3_digitization.json) | [Stroke centers](reference/fig3b_digitization_overlay.png) |
| Fig. 5 | [Vector page](reference/jung_fig5_page.svg) | [Ticks and paths](reference/fig5_digitization.json) | [Curves and squares](reference/fig5_digitization_overlay.png) |
| Fig. 6 | [Vector page](reference/jung_fig6_page.svg) | [Ticks and paths](reference/fig6_digitization.json) | [Curves](reference/fig6_digitization_overlay.png) |

The [Baseline Zr](reference/fig6a_baseline.csv), [temperature](reference/fig6b_baseline.csv), [conductivity](reference/fig6c_baseline.csv) and [gamma](reference/fig6d_baseline.csv) tables illustrate the file names. The suffix identifies the case. The comparison tables retain the signed difference, PALM minus source, at all knots on their common intervals. The radial root-mean-square (RMS) difference integrates the squared linear segments over those intervals $D$. For the PIE comparison we evaluate PALM at each measured radius and give each point equal weight.

$$

E_{\mathrm{radial}}=\sqrt{\frac{\int_D [y_{\mathrm{PALM}}(u)-y_{\mathrm{source}}(u)]^2\,\mathrm du}{\int_D\mathrm du}},\qquad
E_{\mathrm{PIE}}=\sqrt{\frac{1}{138}\sum_{j=1}^{138}[c_{\mathrm{PALM}}(u_j)-c_j]^2}.

$$

## 2. From burnup to conductivity and temperature

### What the material blocks do

In [`inputs/heat_materials.i`](inputs/heat_materials.i), sodium changes heat flow. The resulting temperature changes Zr transport and phase evolution. The new phase field changes porosity again. There is no sodium mass balance, extra Zr source, change of storage volume or direct adjustment to mobility.

| Material block | Inputs | Symbol | Physical output and use |
|---|---|---|---|
| `dense_conductivity` | Total Zr atom fraction and local temperature | $k_0$ | Dense U–Zr conductivity for the sodium correction and final conductivity |
| `porosity` | Gamma phase field and burnup, or a fixed value | $P$ | Pore fraction for both calculations |
| `sodium_infiltration` | Burnup and target level | $P_{\mathrm{Na}}$ | Instantaneous infiltration level |
| `sodium_conductivity` | Local temperature | $k_{\mathrm{Na}}$ | Sodium conductivity |
| `sodium_correction` | The four outputs above | $P_c$ | Dimensionless multiplier |
| `conductivity` | Dense conductivity, porosity and multiplier | $k$ | Effective conductivity for `ADHeatConduction` |
| `heat_source` | Linear power, radius and burnup | $\dot q$ | Uniform volumetric heating for `ADMatHeatSource` |
| `same_state_ratio` | Effective and dense conductivities at the same point | $k/k_0$ | Local ratio for diagnostics |

Let $c$ denote total Zr atom fraction and $B$ fractional burnup. The following equations use [Jung, Eqs. (26)–(35) and the ramp description on p. 5](../../../../doc/paper_Jung_2025#page=5). Here $T$ is in kelvin and conductivities are in W/(m·K). With zero Pu, the normalized molar amounts in Eq. (35) give Zr mass fraction $x$. We use molar masses $M_U=238.02891\,\mathrm{g/mol}$ and $M_{\mathrm{Zr}}=91.224\,\mathrm{g/mol}$ from the [project convention](../../../../doc/Plan_v1.md#41-jung-conductivity-porosity-and-sodium-formulas). This resolves the ambiguity of Eq. (34). The coefficient indices shift between Eq. (27) and Eqs. (28)–(30), so we use constant, linear and quadratic order.

$$

x=\frac{cM_{\mathrm{Zr}}}{cM_{\mathrm{Zr}}+(1-c)M_U},\qquad
k_0=17.5\frac{1-2.23x}{1+1.61x}
+0.0154\,T\frac{1+0.061x}{1+1.61x}+9.38\times10^{-6}T^2.

$$

For phase-dependent porosity, Eq. (33) weights gamma by 0.40 and the combined alpha and beta fraction by 0.13. The porosity ramp ends at 1 at.% burnup. Its local value continues to follow $\phi=\eta_\gamma$. The three fixed cases override this entire porosity expression.

$$

P=\min\!\left(1,\frac{B}{0.010}\right)(0.13+0.27\phi),\qquad
P_{\mathrm{Na}}=p\min\!\left(1,\max\!\left(0,\frac{B-0.010}{0.005}\right)\right).

$$

Only Eq. (32) takes the numerical temperature in degrees Celsius. Equation (31) uses the infiltration level directly. An additional factor of $P$ would change the equation.

$$

\begin{aligned}
\theta&=T-273.15, & k_{\mathrm{Na}}&=93-0.0581\,\theta+1.173\times10^{-5}\theta^2,\\
\lambda&=\frac{k_{\mathrm{Na}}}{k_0}, & P_c&=1-\frac{3P_{\mathrm{Na}}}{1-P}\frac{1-\lambda}{1.163+1.837\lambda},\\
k&=P_c(1-P)^{1.5}k_0 .
\end{aligned}

$$

At zero infiltration or equal conductivities, $P_c=1$. At the independent test state $c=0.23$, $T=900\,\mathrm K$, $\phi=0.40$, $B=0.036$ and $p=0.05$, the formulas give $P=0.238$, $P_c=1.03980$, $k_0=31.14$, $k_{\mathrm{Na}}=61.19$ and $k=21.54$ W/(m·K).

### DP-81 setup and initial conditions

| Quantity | Symbol | Value | Source |
|---|---|---|---|
| Fuel radius and normalized radius | $R,\ u$ | $R=2.17\,\mathrm{mm},\quad u=r/R$ | Jung, pp. 5–6. One axisymmetric radial line. |
| Surface temperature | $T_s$ | 900 K | Jung, p. 5, DP-81 |
| Fresh linear heat generation rate | $q'_0$ | 24000 W/m | Jung, p. 5, DP-81 |
| Final local burnup | $B_{\mathrm{end}}$ | 0.036 or 3.6 at.% | Jung, p. 5 |
| Duration | $t_{\mathrm{end}}$ | 24537600 s or 284 effective full-power days | PALM assumption using the experimental time to peak burnup cited by Jung from Hofman et al. (1996). Jung describes a shorter simulation on p. 6 without giving its duration. |
| Initial Zr atom fraction | $c_0$ | 0.23 | Jung, p. 6, text. The [Step 2.2 reading of Fig. 3a](../step2_2_k0/reference/fig3a_c.csv) is 0.225019. |
| Initial gamma fraction and linear temperature guess | $\phi_0,\ T_{\mathrm{lin}}$ | $\phi_0=0.5-0.1u,\quad T_{\mathrm{lin}}=(990-90u)\,\mathrm K$ | Jung, p. 6, Fig. 3a and accompanying text |

Following Jung’s Eq. (36), `heat_source` supplies uniform volumetric heating to `ADMatHeatSource`. The fixed disk area converts W/m to W/m³. Burnup reduces power once, to 23136 W/m at the end. PALM uses quasi-steady heat flow at each transport step because Eq. (25) lacks a complete transient property set in the paper.

$$

B=0.036\,\frac{t}{t_{\mathrm{end}}},\qquad
\dot q=\frac{q'_0(1-B)}{\pi R^2},\qquad
\frac{1}{r}\frac{\partial}{\partial r}\left(rk\frac{\partial T}{\partial r}\right)+\dot q=0.

$$

At the center $\partial T/\partial r=0$ and at the surface $T=T_s$. Both ends have zero total Zr flux and zero normal phase gradient. The [coupled input](step2_4.i) updates burnup at the start of each time step.

1. Set Jung’s initial fields as prescribed above. The preparation program records these fields in [`paper_initial.csv`](results/paper_initial.csv).
2. Solve [`heat_check.i`](inputs/heat_check.i) at zero burnup with the prescribed composition and phase field held fixed. The linear temperature provides the initial guess. Each porosity gets its own solution.
3. Use that temperature and the prescribed phase field to solve the KKS equations below at each node. [`initial_conditions.csv`](results/initial_conditions.csv) supplies all six fields to `[Functions]` and `[ICs]` in `step2_4.i`. Keeping them together avoids starting a porous case with a dense temperature or an inconsistent phase partition.

### Phase partition and transport retained from Steps 2.2 and 2.3

The Kim–Kim–Suzuki (KKS) model gives phase compositions $c_{\alpha\beta}$ and $c_\gamma$ and a common diffusion potential $w$ in J/m³. A prime denotes a derivative with respect to the phase composition. The interpolation $h$ enters the partition, energies and mobilities. Porosity uses $\phi$ directly.

$$

h=\phi^3(6\phi^2-15\phi+10),\qquad
c=(1-h)c_{\alpha\beta}+h c_\gamma,\qquad
w=f'_{\alpha\beta}=f'_\gamma.

$$

The split Cahn–Hilliard kernels conserve Zr with total flux $J=-M_c\,\nabla w+M_T\,\nabla T/T$. The Allen–Cahn kernels evolve $\phi$. The warm-side beta fraction is $\eta_\beta=(1-\phi)[1+\tanh((T-935.15)/2)]/2$ with $T$ in kelvin. Then $\eta_\alpha=1-\phi-\eta_\beta$. The [Part 2 source notes](../../../../doc/Plan_v1.md#42-jung-source-interpretations) explain the warm-side switch and the double well $g=\phi^2(1-\phi)^2$ used in place of the printed forms in Jung’s Eqs. (3)–(4) and (8).

| Physical quantity | Symbol | Value or prescription | Source |
|---|---|---|---|
| Free-energy density | $f_i$ | $f_{\mathrm{m},i}/V_m$ | [Jung, Eqs. (23)–(24), p. 3](../../../../doc/paper_Jung_2025#page=3), simplified Part 1 form with [SGTE unary functions](../../../../doc/Plan_v1.md#appendix-a-sgte-unary-functions-jmol) |
| Gamma mixing temperature | $T_{\mathrm{ref}}$ | 1010 K | Jung, Eq. (24). Unary terms and alpha/beta mixing use local temperature. |
| Gas constant and molar volume | $R_g,\ V_m$ | 8.31446261815324 J/(mol·K) and 0.00001249 m³/mol | [Part 1 parameters](inputs/parameters.i) and Jung, Table 2, p. 3 |
| Interface width and energy | $l,\ \sigma$ | 500 µm and 0.5 J/m² | Jung, Table 2 |
| Gradient coefficient and barrier height | $\kappa,\ W$ | $3l\sigma=0.00075\,\mathrm{J/m},\quad 6\sigma/l=6000\,\mathrm{J/m^3}$ | Jung, Eq. (12) |
| Phase mobility | $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Jung, Table 2 |
| Alpha diffusion prefactor, activation energy and heat of transport | $D_0^\alpha,\ E_\alpha,\ Q_\alpha^*$ | 2.0e−7 m²/s, 170000 and 200000 J/mol | [Jung, Table 3, p. 4](../../../../doc/paper_Jung_2025#page=4) |
| Beta diffusion prefactor, activation energy and heat of transport | $D_0^\beta,\ E_\beta,\ Q_\beta^*$ | 5.7e−5 m²/s, 180000 and 450000 J/mol | Jung, Table 3 |
| Gamma atomic mobilities | $\beta_U,\ \beta_{\mathrm{Zr}}$ | Depend on gamma composition and local temperature | [Li et al. (2010), Table 2](../../../../doc/paper_Li_2010) via [Step 1.2](../../p1_hirschhorn/step1_2_gamma_kinetics/ReadMe.md) |
| Gamma transport heats for U and Zr | $Q_U^*,\ Q_{\mathrm{Zr}}^*$ | +15060 and −105400 J/mol | [Mohanty et al. (2011), Eq. (3)](../../../../doc/paper_Mohanty_2011), rounded Part 1 values |
| Beta diffusivity and gamma mobility factors | $s_{D,\beta},\ s_\gamma$ | 2.722 and 9.981 | [Hirschhorn et al. (2019), Table 2, p. 7](../../../../doc/paper_Hirschhorn_2019#page=7) |
| Additional beta and gamma thermal factors | $s_{Q,\beta},\ s_{Q,\gamma}$ | 0.617 and 1.395 | Hirschhorn, Table 2. Alpha factors remain 1. |
| Chemical mobility divisor | $f_M$ | 5, applied once | [Step 1.8](../../p1_hirschhorn/step1_8_dp81/ReadMe.md), simplified-energy correction |

[`kinetics.i`](inputs/kinetics.i) keeps the shared gamma multiplier in both fluxes and the Part 1 thermal term $\beta_U Q_U^*-\beta_{\mathrm{Zr}}Q_{\mathrm{Zr}}^*$. Jung prints a sum in Eq. (18), temperature-only mobilities in Eqs. (19)–(20) without numerical prefactors in Table 3, and no explicit divisor in Eq. (13). The [Step 2.2 analysis](../step2_2_k0/ReadMe.md) also documents the difference between the SGTE $T\ln T$ terms and [Jung’s Appendix, p. 9](../../../../doc/paper_Jung_2025#page=9). These choices limit how closely we can reconstruct the transport calculation. We kept all these inputs fixed across the sodium series.

## 3. Checking the conductivity before running the coupled comparison

**First isolate the material equation.** At the final burnup, take $c,T,\phi$ from Figs. 6a, 6b and 6d at a common radius. Apply the equations in Section 2 and compare directly with Fig. 6c. The coupled PALM solution does not enter this calculation. Each linked table includes all source knots and 10001 evenly spaced radii on the shared interval.

All quantities except the last column are center values. All conductivities and their differences are in W/(m·K).

| Sodium | Zr | K | Gamma | Porosity | Eq. (26) | Fig. 6c | Difference | Radial RMS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [5%](results/fixed_state_comparison.csv) | 0.4690 | 976.65 | 0.9998 | 0.4000 | 12.43 | 15.38 | −2.95 | 3.33 |
| [25%](results/na25/fixed_state_comparison.csv) | 0.4733 | 961.93 | 0.8192 | 0.3512 | 16.59 | 21.08 | −4.49 | 4.84 |
| [50%](results/na50/fixed_state_comparison.csv) | 0.4055 | 955.83 | 0.6509 | 0.3058 | 23.21 | 27.33 | −4.12 | 4.02 |

**Next isolate the heat equation.** Integrating the steady cylindrical heat balance inward from the last common point $u_b$ gives

$$

T(u)=T_{\mathrm{Fig.\,6b}}(u_b)+\frac{q'_0(1-B)}{2\pi}\int_u^{u_b}\frac{v}{k(v)}\,\mathrm dv.

$$

Use the same outer temperature in both tests. First insert Fig. 6c directly. Then hold the published composition and phase fixed and update the printed conductivity at each new temperature until the maximum temperature update falls below $10^{-10}\,\mathrm K$. Temperatures and RMS differences from Fig. 6b are in K.

| Sodium | Fig. 6b center | Center using Fig. 6c | Radial RMS | Center using printed law | Radial RMS |
|---|---:|---:|---:|---:|---:|
| 5% | 976.65 | 976.65 | 0.013 | 989.20 | 8.033 |
| 25% | 961.93 | 961.94 | 0.019 | 973.98 | 8.383 |
| 50% | 955.83 | 955.84 | 0.021 | 963.54 | 5.457 |

The plotted conductivity accounts for the plotted temperature. At 5% the material equation alone raises the reconstructed center from about 976.65 to 989.20 K. The fully coupled result is 989.24 K. That similarity at the center does not imply similar composition or phase profiles.

![Conductivity at the published states, signed gaps, reconstructed temperatures and inferred sodium levels](results/fixed_state_comparison.png)

**Can a different sodium interpretation or Zr conversion remove the discrepancy?**

1. At fixed fields, $k$ is linear in sodium level. Let $k_d$ be its dry value. Solving Eq. (31) backward at each radius gives $p_{\mathrm{needed}}=p(k_{\mathrm{Fig.\,6c}}-k_d)/(k-k_d)$. The inferred levels vary with radius. Multiplying the target by porosity instead increases the conductivity RMS differences to 3.86, 7.68 and 9.83 W/(m·K). We used neither alternative in the solver.
2. For any physical Zr mass fraction, $k_0$ is largest at zero Zr. With temperature and porosity held fixed, the corrected conductivity also increases with $k_0$ throughout the sampled range. To see this, set $z=k_0$, $K=k_{\mathrm{Na}}$ and $A=3p/(1-P)$. After dividing by the positive porosity factor, the function is $F(z)=z+A z(K-z)/(1.163z+1.837K)$. Its slope decreases with $z$ and at $z=K$ is $1-p/(1-P)$. The tables verify $k_0(0,T)\le K$ and $p<1-P$ here. Thus setting Zr to zero gives an upper bound at the published $T,\phi,p$.

| Target | Required sodium range | Outer bound in W/(m·K) | Outer Fig. 6c in W/(m·K) | Radial span above bound |
|---|---:|---:|---:|---:|
| 5% | 23.9–39.6% | 31.97 | 36.17 | 17.1% |
| 25% | 54.3–70.9% | 34.72 | 40.92 | 52.9% |
| 50% | 74.5–81.5% | 38.38 | 42.89 | 38.2% |

The bound concerns the stated law at fixed temperature, porosity and target. Changing the atom-to-mass conversion alone cannot account for all of Fig. 6c. The [verification results](results/verification.json) include the full calculations and the same tests for Fig. 5.

## 4. Which profile is the Baseline?

Jung calls Fig. 3b the Baseline. The black curves in Figs. 5 and 6 are identical, but the visible Fig. 3b traces lie closer to the **orange 30% constant-porosity curves**. This is a comparison within the paper. No solver profile is used. The left panel has gaps because PIE markers obscure the original Zr line.

![Visible Fig. 3b strokes compared with the black Baseline and the orange constant-porosity curves](results/source_consistency.png)

| Fig. 3b quantity | Shared radial coverage | RMS against black | RMS against orange |
|---|---:|---:|---:|
| [Zr fraction](results/fig3b_source_c.csv) | 43.41% | 0.05058 | 0.00188 |
| [Gamma fraction](results/fig3b_source_phi.csv) | 97.19% | 0.07878 | 0.00403 |

The descending gamma crossing at 0.75 is near $u=0.3723$ in Fig. 3b, 0.3727 on the orange curve and 0.3906 on the black one. We cannot establish which input produced Fig. 3b. We keep the printed labels, use Fig. 6 for the three-level comparison and show Fig. 3b separately. The same Baseline receives no extra statistical weight.

![Baseline against visible Fig. 3b Zr and gamma, alpha and beta strokes with the printed zone boundaries](results/fig3b_comparison.png)

| Fig. 3b data | Source coordinates | Radial coverage | PALM minus source RMS |
|---|---|---:|---:|
| [Zr](results/fig3b_c_comparison.csv) | [Black](reference/fig3b_c.csv) | 43.41% | 0.1483 |
| [Gamma](results/fig3b_phi_comparison.csv) | [Gold](reference/fig3b_phi.csv) | 97.19% | 0.1853 |
| [Alpha](results/fig3b_eta_alpha_comparison.csv) | [Red](reference/fig3b_eta_alpha.csv) | 65.11% | 0.2656 |
| [Beta](results/fig3b_eta_beta_comparison.csv) | [Blue](reference/fig3b_eta_beta.csv) | 96.39% | 0.2223 |

The two printed zone lines are at $u\approx0.3854$ and $0.6671$. The alpha and beta strokes cross between 0.6272 and 0.6304. The modeled equality lies between 0.761 and 0.762. Each marker has its own definition. We do not use the zone lines as phase crossings.

## 5. Coupled results and the dry control

### Fig. 6 center values and complete profiles

Each link opens a final radial profile. Temperatures are in K and conductivities in W/(m·K). Differences are PALM minus Jung. The center temperature rise is the listed center temperature minus 900 K.

| Sodium | PALM Zr | Fig. 6a | Zr difference | PALM K | Fig. 6b | K difference | PALM conductivity | Fig. 6c |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [5%](results/final_profile.csv) | 0.5035 | 0.4690 | +0.0344 | 989.24 | 976.65 | +12.59 | 12.04 | 15.38 |
| [25%](results/na25/final_profile.csv) | 0.4765 | 0.4733 | +0.0033 | 976.54 | 961.93 | +14.61 | 15.13 | 21.08 |
| [50%](results/na50/final_profile.csv) | 0.4514 | 0.4055 | +0.0459 | 964.75 | 955.83 | +8.92 | 18.97 | 27.33 |

In Fig. 6a, increasing sodium from 5% to 25% raises center Zr by 0.00425. PALM lowers it by 0.02693. At 50%, Fig. 6d shows a center gamma fraction of 0.651. PALM still gives 0.99978. A similar center Zr value for the 25% case therefore conceals substantial phase and profile differences.

| Sodium | Zr RMS | Temperature RMS in K | Conductivity RMS in W/(m·K) | Gamma RMS | PIE mean difference | PIE point RMS |
|---|---:|---:|---:|---:|---:|---:|
| [5%](results/summary.json) | 0.1418 | 9.78 | 6.61 | 0.2013 | −0.0100 | 0.1088 |
| [25%](results/na25/summary.json) | 0.1086 | 10.10 | 7.09 | 0.2149 | −0.0165 | 0.1136 |
| [50%](results/na50/summary.json) | 0.0638 | 6.34 | 5.57 | 0.1701 | −0.0271 | 0.1045 |

The four signed Baseline tables cover [Zr](results/fig6a_comparison.csv), [temperature](results/fig6b_comparison.csv), [conductivity](results/fig6c_comparison.csv) and [gamma](results/fig6d_comparison.csv). The [PIE table](results/pie_comparison.csv) retains all 138 individual differences. Other cases use the same names in their own directories.

### Center changes relative to 5% sodium

| Comparison | PALM change in atom fraction | PALM change in K | Curve change in atom fraction | Curve change in K | [Jung’s abstract, p. 1](../../../../doc/paper_Jung_2025#page=1) |
|---|---:|---:|---:|---:|---|
| Dense minus Baseline | −0.24322 | −31.72 | −0.15961 | −33.25 | Decrease of 0.17 at.% and 36 K |
| 50% minus Baseline | −0.05203 | −24.49 | −0.06350 | −20.82 | Decrease of 0.7 at.% and approximately 20 K |

The curve changes correspond to **15.96 and 6.35 atomic percentage points**. The abstract’s two concentration statements are inconsistent with those readings. We use the plotted values and keep the abstract’s wording and units separate.

### Interior depletion and the surface decline

The gamma edge is the first outward descending crossing of $\phi=0.75$ for a central gamma region. The alpha/beta equality uses 935.15 K with nonzero non-gamma fraction. The Fig. 6 equality is inferred from temperature. Fig. 3b provides a separate direct observation. All positions below are $u=r/R$. A dash indicates an absent central crossing.

| Sodium | Gamma edge | Fig. 6d | Alpha/beta | Fig. 6b inferred | Trough position | Fig. 6a position | Minimum Zr | Fig. 6a minimum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5% | 0.3572 | 0.3906 | 0.7611 | 0.6970 | 0.370 | 0.574 | 0.0150 | 0.0143 |
| 25% | 0.3183 | 0.1271 | 0.7216 | 0.6372 | 0.414 | 0.525 | 0.0142 | 0.0214 |
| 50% | 0.1842 | — | 0.6675 | 0.5938 | 0.427 | 0.468 | 0.0212 | 0.0776 |

The trough is the lowest interior turning minimum inward of the first alpha/beta equality. We retain all bracketed crossings and the span of each flat minimum in [`summary.json`](results/summary.json) and [`verification.json`](results/verification.json). To describe width, we also measure every interval with $c<c_0$ inward of that equality. For the 5% run this gives 0.3523–0.7271. Fig. 6a gives two intervals, 0.5170–0.6404 and 0.6504–0.6970. Their combined widths are 0.3748 in PALM and 0.1700 in the paper.

![Zr in the interior and in the outer ten percent of the radius](results/depletion.png)

At $u=0.95$ PALM still gives about 0.22 in all three cases. Jung’s curves have already fallen appreciably there. The last shared point is near $u=0.998982$. The last column is the actual simulated surface.

| Sodium | PALM at 0.95 | Fig. 6a at 0.95 | PALM at last point | Fig. 6a last point | PALM at 1 |
|---|---:|---:|---:|---:|---:|
| 5% | 0.2228 | 0.0989 | 0.0296 | 0.0150 | 0.0281 |
| 25% | 0.2244 | 0.1449 | 0.0327 | 0.0156 | 0.0309 |
| 50% | 0.2257 | 0.1737 | 0.0367 | 0.0161 | 0.0345 |

### How much of the change comes directly from sodium?

We checked [Step 2.3](../step2_3_porosity/ReadMe.md) against the new runs using the executable, input hashes, controls, initial fields and final profiles. At zero target the common time histories and the final fields agree exactly at saved precision. All three sodium levels follow the same dry history up to 1 at.% within roundoff. The 5% center temperature peaks there.

| Burnup in at.% | Time in s | Sodium level | Mean porosity | Center multiplier | Center K | Center Zr |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 1 | 959.59 | 0.2300 |
| 1 | 6816000 | 0 | 0.28092 | 1 | 996.91 | 0.3253 |
| 1.5 | 10224000 | 0.05 | 0.26607 | 1.05188 | 991.27 | 0.3851 |
| 3.6 | 24537600 | 0.05 | 0.26085 | 1.06167 | 989.24 | 0.5035 |

[Burnup histories](results/sodium_history.png) · [Four checkpoint profiles](results/burnup_profiles.csv) · [Dry comparison statistics](results/dry_comparison.json)

The dry phase-dependent center finishes at 993.36 K with Zr fraction 0.51227 and conductivity 11.252 W/(m·K). Starting at each dry final state, first change only the sodium target, then replace composition and temperature together, then replace porosity using the new phase field. The three increments sum to the wet minus dry difference. Their allocation depends on this order. They are evaluations of the same equation at saved states.

| Target | Sodium at center | Composition and temperature at center | Porosity at center | Total at center | Largest absolute porosity contribution | Its radius |
|---|---:|---:|---:|---:|---:|---:|
| [5%](results/dry_comparison.csv) | +0.69698 | +0.08854 | +0.00001 | +0.78553 | 11.52 | 0.369 |
| [25%](results/na25/dry_comparison.csv) | +3.48492 | +0.39281 | +0.00009 | +3.87782 | 7.91 | 0.369 |
| [50%](results/na50/dry_comparison.csv) | +6.96984 | +0.74254 | +0.00206 | +7.71444 | 5.78 | 0.362 |

All increments are in W/(m·K). At the center the phase-dependent cases remain nearly pure gamma. Near the moving gamma edge the change in local porosity can dominate the direct sodium term. [The four radial plots](results/feedback.png) show where these contributions change sign.

## 6. Fig. 5 and the constant-porosity interpretation

![Fig. 5 predictions compared with the phase-dependent Baseline, the dry dense control and the three 5% sodium alternatives](results/fig5_comparison.png)

The red dense case stays dry. The black Baseline is the same calculation as in Section 5. For the other three colors, open the linked figures to see **both** the dry and the 5% calculations. The comparison tests two possible settings. The authors’ setting is still unknown.

| Porosity | Fig. 5a center | Dry Zr | 5% Zr | Fig. 5b center in K | Dry K | 5% K |
|---|---:|---:|---:|---:|---:|---:|
| 0% | 0.3094 | 0.2602 | — | 943.40 | 957.52 | — |
| [10%](results/p10/comparison.png) | 0.3589 | 0.4129 | 0.4184 | 950.54 | 967.11 | 965.12 |
| [20%](results/p20/comparison.png) | 0.4339 | 0.4675 | 0.4628 | 959.92 | 980.16 | 977.45 |
| [30%](results/p30/comparison.png) | 0.4672 | 0.5099 | 0.5033 | 972.68 | 998.31 | 994.52 |

The first five numerical columns below compare conductivity in W/(m·K) at Jung’s published fields. The final two columns compare Zr from the coupled runs against Fig. 5a over the shared radius.

| Porosity | Fig. 5c center | Dry center | 5% center | Dry RMS | 5% RMS | Dry Zr RMS | 5% Zr RMS |
|---|---:|---:|---:|---:|---:|---:|---:|
| [10%](results/p10/fixed_state_comparison.csv) | 32.96 | 24.12 | 25.00 | 9.07 | 8.20 | 0.0538 | 0.0542 |
| [20%](results/p20/fixed_state_comparison.csv) | 26.20 | 18.56 | 19.39 | 7.82 | 7.01 | 0.0958 | 0.0943 |
| [30%](results/p30/fixed_state_comparison.csv) | 21.22 | 14.74 | 15.50 | 6.69 | 5.95 | 0.1127 | 0.1152 |

Keeping sodium at 5% lowers the predicted temperature at each fixed porosity. It still leaves a center conductivity deficit of 5.72–7.97 W/(m·K) at the published states. The near coincidence of the 30% and Baseline center Zr values does not extend to their full profiles. [Step 2.3](../step2_3_porosity/results/comparison.png) supplies the dry comparison.

## 7. Two physical assumptions and what remains unknown

**Initial inventory.** We follow the stated uniform 0.23. The area mean in this closed, constant-volume geometry is $\bar c=2\int_0^1u\,c(u)\,\mathrm du$. The three [Fig. 6a paths](results/source_response.csv) cover 99.80% of the disk area. Their means over the covered area are 0.22543–0.22544. Even an unresolved annulus filled with pure Zr would only raise the full mean to about 0.2270. The initial plot in [Fig. 3a, read in Step 2.2](../step2_2_k0/reference/fig3a_c.csv) gives about 0.2250. Nominal 10 wt.% Zr converts to 0.22476. This motivates the separate 0.225 run.

**Duration.** The shorter case uses 142 days, or 12268800 s, with the same final burnup. Its ramp endpoints are 3408000 and 5112000 s. This changes the time available for diffusion, leaving the final heating power unchanged. Each sensitivity changes just one assumption.

| Case | Center Zr | Center K | Gamma edge | Interior trough position | Fig. 6a RMS | Fig. 6b RMS in K |
|---|---:|---:|---:|---:|---:|---:|
| [Baseline](results/summary.json) | 0.5035 | 989.24 | 0.3572 | 0.370 | 0.1418 | 9.78 |
| [0.225](results/sensitivity/inventory/summary.json) | 0.5014 | 988.42 | 0.3494 | 0.362 | 0.1464 | 9.29 |
| [142 days](results/sensitivity/half_time/summary.json) | 0.4263 | 988.92 | 0.3680 | 0.386 | 0.1424 | 10.07 |

[Four profiles for both sensitivities](results/sensitivity_comparison.png)

Halving the duration moves the center concentration below the paper’s value while leaving most of the center temperature difference. Neither sensitivity moves the trough to 0.574. **The exact discrepancy remains unresolved.** The local material check already differs before any mobility, duration or phase evolution enters. The remaining transport differences can also depend on the initial inventory, unreported time and kinetic assumptions. The most useful missing information is the authors’ conductivity implementation, the actual cases used for Fig. 3b and the dashed Fig. 5 series, the time and mobility inputs, and the original radial data. We did not tune parameters to the curves.

## 8. Numerical checks

### Mesh and time controls

The coupled input uses linear radial elements, BDF2, adaptive time steps, Newton iteration and MUMPS. The main mesh has 1000 elements, a 10 s first step and a 100000 s cap. Refinement uses 2000 elements, 5 s and 50000 s. Jung specifies 1000 elements and adaptive implicit stepping. The detailed controls follow [the project plan](../../../../doc/Plan_v1.md#42-jung-source-interpretations). The Newton tolerances `nl_rel_tol=1e-9` and `nl_abs_tol=1e-11` control the nonlinear solve.

The table reports refined minus main on the union of the meshes. “Maximum” means maximum absolute radial difference. The final three rows are the constant porosities with 5% sodium.

| Case | Steps main / refined | Center Zr change | Zr RMS | Maximum Zr | Maximum K | Maximum conductivity in W/(m·K) | Maximum gamma |
|---|---:|---:|---:|---:|---:|---:|---:|
| [5%](results/refinement_comparison.json) | 321 / 551 | −0.0000092 | 0.000306 | 0.01198 | 0.000617 | 0.1909 | 0.00119 |
| [25%](results/na25/refinement_comparison.json) | 324 / 551 | −0.0000073 | 0.000280 | 0.00149 | 0.005524 | 0.1028 | 0.00551 |
| [50%](results/na50/refinement_comparison.json) | 329 / 558 | −0.0000075 | 0.000221 | 0.00117 | 0.002392 | 0.0593 | 0.00311 |
| [10% P](results/p10/refinement_comparison.json) | 285 / 531 | −0.0000026 | 0.000026 | 0.00032 | 0.000242 | 0.0093 | 0.00094 |
| [20% P](results/p20/refinement_comparison.json) | 284 / 529 | −0.0000030 | 0.000042 | 0.00064 | 0.000270 | 0.0155 | 0.00091 |
| [30% P](results/p30/refinement_comparison.json) | 284 / 528 | −0.0000049 | 0.000107 | 0.00486 | 0.000537 | 0.0981 | 0.00176 |

[Refinement differences](results/refinement_comparison.png) · [Refined Fig. 6 comparison](results/refinement/comparison.png) · [Refined Fig. 5 comparison](results/refinement/fig5_comparison.png)

The Baseline’s largest Zr difference occurs at $u=0.3525$, on a steep gradient. The following tests vary mesh or time cap separately, keeping the 10 s first step. Each difference is relative to the main Baseline.

| Single change | Steps | Center Zr change | Zr RMS | Maximum Zr | Maximum K | Maximum gamma |
|---|---:|---:|---:|---:|---:|---:|
| [500 elements](results/sensitivity/mesh_500/baseline_comparison.json) | 295 | −0.0000095 | 0.000719 | 0.02072 | 0.001861 | 0.00605 |
| [2000 elements](results/sensitivity/mesh_2000/baseline_comparison.json) | 348 | +0.0000024 | 0.000305 | 0.01202 | 0.000538 | 0.00123 |
| [50000 s cap](results/sensitivity/time_half/baseline_comparison.json) | 522 | −0.0000117 | 0.000007 | 0.00008 | 0.000179 | 0.00013 |
| [25000 s cap](results/sensitivity/time_quarter/baseline_comparison.json) | 1010 | −0.0000118 | 0.000007 | 0.00003 | 0.000203 | 0.00011 |

Only the [500-element run](results/sensitivity/mesh_500/thermal_history.csv) exceeded unit gamma, reaching 1.002426 at 0.4140 at.% burnup. We retained the raw field. Comparing the local law with the same state at $\phi=1$ gives a maximum porosity increase of 0.000271 and conductivity decrease of 0.01219 W/(m·K). This diagnostic has no effect on the solver.

### Conservation, solver records and independent checks

- **Time histories.** All 19 runs saved their initial state, both ramp endpoints and the prescribed end time. The main 50% run retried step 181 at 50000 s after a 100000 s attempt failed its line search. The runner initially treated that message as terminal. We corrected the log check and repeated the run. The completed history has 329 accepted steps and one cutback. All other runs have zero cutbacks. The serial logs contain OPAL/PMIx socket warnings.
- **Heat balance.** At zero burnup the independent radial integral for uniform composition and initial porosity $P_i$ satisfies $(1-P_i)^{1.5}\int_{T_s}^{T(r)} k_0(c_0,\tau)\,\mathrm d\tau=\dot q(R^2-r^2)/4$. The largest absolute temperature difference over the [fresh checks](results/heat_checks/fresh_comparison.csv) was 0.000318 K across all meshes. During irradiation we reconstructed the weak heat balance and material means with two Gauss points per element and the cylindrical weight. The largest surface reaction discrepancy from integrated power was $1.48\times10^{-7}\,\mathrm{W/m}$. The [Baseline table](results/heat_balance.csv) also records the one-sided boundary flux estimate, 23166.63 W/m at the end, and the discrete reaction, 23136.00 W/m. A boundary gradient on one finite element has a spatial discretization error.
- **Fields and inventory.** Across accepted states the largest absolute drift in mean Zr was $1.84\times10^{-15}$ or less. The alpha/beta and gamma phase compositions stayed in 0.01148–0.01780 and 0.08472–0.68747, respectively. Conductivity ranged from 11.25 to 37.38 W/(m·K). All evaluated logarithms and conductivity denominators were valid. [Reconstructed and solver-reported area means](results/sodium_history.csv) differed by at most $2.63\times10^{-13}$ W/(m·K) for conductivities and $6.0\times10^{-15}$ for fractions and multipliers.
- **KKS constraints.** We integrated the three weak residuals against each linear basis function, dividing by its weighted volume and by $R_g T/V_m$ for potential residuals. The maxima over positive-time checkpoints were $4.73\times10^{-11}$ for partition, $1.50\times10^{-10}$ for equal potentials and $4.61\times10^{-13}$ for the definition of $w$. Initialization solves KKS at nodes. The nonlinear interpolated initial fields have separate weak residuals. Across later checkpoints, direct nodal discrepancies reached 0.000994 in partition and 18.75 J/mol in potential. The finite element equations constrain weighted integrals. [Checkpoint records](results/summary.json) retain both measures.

## 9. Script reference

Run the commands from `palm/problem/uzr/p2_jung/step2_4_sodium/`. The `analysis` conda environment supplies Python 3.11, NumPy, Pillow and Matplotlib. Extraction also uses Poppler’s `pdftocairo` and `pdfimages`. The `moose` environment runs the compiled PALM application at `../../../../palm-opt` with PETSc and MUMPS. These records use MOOSE commit `832d6f35e1` and PETSc 3.23.0. Keep [Step 2.3](../step2_3_porosity/ReadMe.md) and the [Step 1.2 gamma mobility library](../../p1_hirschhorn/step1_2_gamma_kinetics/scripts/gamma_mobilities.py) in place.

**To redraw all figures from saved tables**, run only `conda run --no-capture-output -n analysis python -B scripts/plot.py`. The program uses the local `reference/` and `results/` trees and the matching dry tables in Step 2.3.

### Full workflow in order

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --jobs 5
conda run --no-capture-output -n analysis python -B scripts/checks.py
conda run --no-capture-output -n analysis python -B scripts/analyze.py
conda run --no-capture-output -n analysis python -B scripts/plot.py
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v
```

Each stage replaces its own generated files. Skip extraction if the stored coordinates are unchanged. The main Baseline is under `results/`. Other main runs use `results/na25/`, `results/na50/`, `results/p10/`, `results/p20/` and `results/p30/`. Refined cases mirror those paths under `results/refinement/`. Additional runs use `results/sensitivity/<case>/`. The analysis checks the matching dry inputs and application hashes. If PALM has been rebuilt, regenerate the corresponding Step 2.3 controls with the same executable before a new paired analysis.

| Program | Inputs, function and outputs | Invocation and options |
|---|---|---|
| [`scripts/digitize.py`](scripts/digitize.py) | Reads [the local Jung paper](../../../../doc/paper_Jung_2025), pp. 6–8. Writes the JPEG, two SVG pages, eight panel crops, 32 vector profiles, four raster profiles, one PIE series and calibration JSON to `reference/`. | First command above. No flags. |
| [`scripts/run.py`](scripts/run.py) | Runs the fresh heat input, calls `thermodynamics.prepare`, then runs `step2_4.i`. Records settings, command lines, input hashes, logs, CSV histories, raw radial profiles and Exodus files. Its `accepted(log)` function also checks retry sequences for `diagnostics.py`. | Second command. `--case all` and `--mesh both` are defaults. `--jobs` sets concurrent serial processes, default 1. `--checks-only` runs just fresh heat. Case choices appear below. |
| [`scripts/checks.py`](scripts/checks.py) | Uses the reference coordinates and fresh heat solutions for all 19 cases. Writes `heat_checks/fresh_comparison.csv` per run, six `fixed_state_comparison.csv` tables, two `fig3b_source_*.csv` tables and `results/verification.json`. No coupled fields enter the material check. | Third command. No flags. Can run after `run.py --checks-only` for all cases. |
| [`scripts/analyze.py`](scripts/analyze.py) | Reads completed solver outputs, logs, inputs, source CSVs and matching Step 2.3 controls. Writes histories, checkpoints, final profiles, signed comparisons, [fluxes](results/final_flux.csv), response tables, summaries and numerical differences. | Fourth command. `--mesh main` covers the six main and seven additional cases. `--mesh refinement` covers the six finer cases. Default `--mesh both` also computes paired differences. |
| [`scripts/plot.py`](scripts/plot.py) | Reads saved source coordinates, crops, dry results and Step 2.4 analysis tables. Writes three calibration overlays in `reference/` and PNG/PDF figures under `results/`. Uses `.cache/matplotlib/`. | Fifth command. `--reference-only` draws just the calibration overlays. `--main-only` omits the finer runs and refinement figure. |
| [`tests/test_model.py`](tests/test_model.py) | Tests material limits, KKS initialization, heat integration, retries, masks, dry equivalence, conservation, time controls, material averages and decomposition using saved data. Prints the test report. | Sixth command, after processing both meshes. |

### How to repeat one case

The following command selects 50% sodium on the main mesh. It sets `sodium_target=0.5` in both MOOSE inputs and places the outputs in `results/na50/`. The [recorded solver command](results/na50/sodium_command.json) shows each override. With the other cases already available, rerun the checks, analysis and plotting commands above to refresh the comparisons.

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --case na50 --mesh main
```

- `--case principal` selects `baseline`, `na25`, `na50`, `p10`, `p20` and `p30`. Each accepts `--mesh main`, `--mesh refinement` or `--mesh both`.
- `--case sensitivity` selects `mesh_500`, `mesh_2000`, `time_half`, `time_quarter`, `inventory`, `half_time` and `zero`. These cases have only the main directory layout. The first two change element count, the next two change the time cap, and `half_time` changes total duration.
- `--case` also accepts any single name above. `--case all` runs both groups on the applicable meshes. Case values come from `scripts/heat.py`. Command-line overrides supplied by the runner take precedence over [the bare input defaults](inputs/heat_parameters.i).
- Local `sodium_profile_*.csv` files, `sodium.log`, `heat_checks/fresh.log`, Exodus files and caches are ignored by Git. A clean checkout can plot the saved data. Full analysis requires the raw histories and profiles from a solver run.

### Preparation and library interfaces

These examples use the same step directory. The second command rewrites the Baseline initialization from the existing fresh heat solve. The others print values.

```bash
conda run --no-capture-output -n analysis python -B scripts/heat.py
conda run --no-capture-output -n analysis python -B scripts/thermodynamics.py --case baseline --mesh main
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from comparison import curve; print(curve('na25','T_K')[1][0])"
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import completed; print(completed('baseline','main')[2])"
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.4,.5,950.))"
```

| Module | Inputs, interface and effects | Callers |
|---|---|---|
| [`scripts/heat.py`](scripts/heat.py) | `controls(case,mesh)`, `times(case)` and `directory(case,mesh)` supply settings and paths. `materials(case,c,t,phi,b)` returns all heat properties. `homogeneous_profile(r,p,b,c)` returns fresh temperatures for zero burnup. Also supplies table I/O and hashes. Running it prints center temperatures. | All workflow programs, comparison, diagnostics and tests |
| [`scripts/thermodynamics.py`](scripts/thermodynamics.py) | `prepare(case,mesh)` reads `heat_checks/fresh_profile_0001.csv` and `fresh.csv` and solves `partition(c,phi,t)`. Writes [initial fields](results/paper_initial.csv), [solver input data](results/initial_conditions.csv) and [initialization diagnostics](results/initialization.json). Optional `--case` selects a single case, default `baseline`. `--mesh` selects `main` (default) or `refinement`. | `run.py` calls preparation. Analysis, diagnostics, kinetics and tests use the switches or energies. |
| [`scripts/comparison.py`](scripts/comparison.py) | `curve(case,field)` and `raster_segments(field)` read validated coordinates. `regions` returns crossings, minima and inventory. `compare` and `compare_raster` write signed radial tables. | `checks.py`, `analyze.py`, `plot.py` and tests |
| [`scripts/diagnostics.py`](scripts/diagnostics.py) | `completed(case,mesh)` checks hashes, solver logs and time controls. `snapshot` reads a raw profile. `heat_balance` and `kks_checks` return residuals and integrated values in memory. | `analyze.py` and tests |
| [`scripts/kinetics.py`](scripts/kinetics.py) | `evaluate(ca,cg,phi,t)` returns chemical and thermal mobilities via the Step 1.2 library. `flux_table(data)` returns component fluxes at two Gauss points per element. Positive flux is outward. | `analyze.py` writes the array to `final_flux.csv`. |
