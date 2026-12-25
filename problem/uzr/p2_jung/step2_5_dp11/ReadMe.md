# Step 2.5 — Transferring the DP-81 Baseline to DP-11

**DP-11 develops a Zr-rich center, but the depleted region is too far inward.** At the first clearly visible point on Jung’s Zr curve, $r/R=0.0157$, PALM gives 0.6536 and Fig. 4 gives 0.4871. The calculated interior minimum occurs at $r/R=0.443$. Visible portions of the low, nearly flat region in the paper lie between 0.646 and 0.695.

**The discrepancy remains unresolved.** Under the adopted steady heat balance, even a conservative conductivity bound places the alpha/beta crossing farther outward than the crossing in the paper. [Section 4](#4-why-the-phase-crossing-is-difficult-to-reproduce) shows the calculation and its limits. The shorter-duration run reduces the center Zr difference but barely shifts the trough.

[Input file](step2_5.i) · [Figure in PDF](results/comparison.pdf) · [Final fields](results/final_profile.csv) · [All runs](results/response.csv) · [Two-pin report](../README.md) · [Commands](#7-script-reference)

![DP-11 Zr and phase profiles compared with the visible portions of Jung Fig. 4. Gray squares are experimental Zr readings.](results/comparison.png)

Blue shows the calculated profiles. Dashed red shows the visible parts of Jung’s predictions. Gray squares represent post-irradiation examination (PIE) measurements. The vertical lines are the authors’ zone boundaries. Fig. 4 contains no DP-11 temperature or conductivity profile.

## 1. What changed from Step 2.4

[Step 2.5 of the plan](../../../../doc/Plan_v1.md#step-25--dp-11-and-the-two-pin-comparison) asks whether the [DP-81 Baseline](../step2_4_sodium/ReadMe.md) transfers to another pin without refitting. We started DP-11 with fresh fuel. The two pins use identical heat material, free-energy and transport laws. The operating conditions, burnup history and assumed length of irradiation change together.

The source is [Jung, Kim and Chang (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*](../../../../doc/paper_Jung_2025), Annals of Nuclear Energy 224, 111679. [Page 5](../../../../doc/paper_Jung_2025#page=5) supplies the heat equations and pin conditions. [Page 6](../../../../doc/paper_Jung_2025#page=6) supplies Fig. 4 and the discussion of the initial state. We use Fig. 4 only for comparison.

| Physical quantity | Symbol | DP-81 | DP-11 | Basis |
|---|---|---:|---:|---|
| Fuel radius | $R$ | 2.17 mm | 2.17 mm | Jung, Section 3, p. 5 |
| Surface temperature | $T_s$ | 900 K | 910 K | Jung, p. 5 |
| Initial linear heat generation rate | $q'_0$ | 24000 W/m | 25000 W/m | Jung, p. 5 |
| Final local burnup as a fraction | $B_f$ | 0.036 | 0.077 | Jung, p. 5 |
| End time | $t_f$ | 24537600 s | 50383872 s | [Plan, Section 4.2](../../../../doc/Plan_v1.md#42-jung-source-interpretations) |
| Final linear heat rate | $q'_0(1-B_f)$ | 23136 W/m | 23075 W/m | Jung, Eq. (36) |
| Initial Zr atom fraction | $c_0$ | 0.23 | 0.23 | DP-81 text on p. 6, transferred to DP-11 |
| Sodium target | $p$ | 0.05 | 0.05 | Common Baseline on p. 6 |

Jung reports a shortened calculation without supplying its duration. The 284 effective full-power days cited from Hofman et al. (1996) refer to experimental DP-81 irradiation to peak burnup. We use the project’s assumed scaling for DP-11.

$$

t_f=284\left(\frac{0.077}{0.036}\right)\left(\frac{24}{25}\right)\,\mathrm{days}
=583.146667\,\mathrm{days}\ \text{(approximately)}.

$$

### Starting fields and boundary conditions

1. Use normalized radius $u=r/R$ and set $c_0=0.23$, gamma phase field $\phi_0=0.5-0.1u$ and temperature guess $T_{\mathrm{guess}}=(1000-90u)\,\mathrm K$. These are transferred from DP-81. The file [`paper_initial.csv`](results/paper_initial.csv) records the assumed fields for consistency with Step 2.4. Fig. 4 reports final profiles only.
2. At zero burnup, [`inputs/heat_check.i`](inputs/heat_check.i) solves the heat equation with composition and phase held fixed. The center relaxes from 1000 to 971.42218 K. The independent [integral calculation](results/heat_checks/fresh_comparison.csv) gives 971.42209 K.
3. At each node, solve the Kim–Kim–Suzuki (KKS) partition and equal-potential equations at that temperature, keeping the stated phase field. The [six initial fields](results/initial_conditions.csv) allow `Functions` and `ICs` in [`step2_5.i`](step2_5.i) to start together from a consistent state. The [initialization record](results/initialization.json) gives the residuals.

The 1D axisymmetric mesh uses linear elements. The center has zero heat flux, the surface stays at 910 K, and both ends have zero total Zr flux and zero normal phase gradient. The source is uniform in space. Burnup reduces the power once. We use quasi-steady conduction because Jung’s transient Eq. (25) lacks a complete thermal storage data set.

$$

B(t)=B_f\frac{t}{t_f},\qquad
\dot q=\frac{q'_0(1-B)}{\pi R^2},\qquad
\frac{1}{r}\frac{\partial}{\partial r}\left(rk\frac{\partial T}{\partial r}\right)+\dot q=0.

$$

## 2. From phase fractions to heat flow and Zr transport

### Thermal material chain

[`inputs/heat_parameters.i`](inputs/heat_parameters.i) sets the pin constants. [`inputs/heat_materials.i`](inputs/heat_materials.i) is identical to Step 2.4. The following formulas implement [Jung, Eqs. (26)–(36), p. 5](../../../../doc/paper_Jung_2025#page=5). Temperatures use kelvin and conductivities use W/(m·K).

**Dense fuel.** `dense_conductivity` takes total Zr atom fraction $c$ and local temperature $T$. Normalizing the molar amounts in Eq. (35) gives the Zr mass fraction $x$. We use $M_U=238.02891\,\mathrm{g/mol}$ and $M_{\mathrm{Zr}}=91.224\,\mathrm{g/mol}$ and no Pu. The [plan’s material interpretation](../../../../doc/Plan_v1.md#41-jung-conductivity-porosity-and-sodium-formulas) resolves the composition ambiguity in Eq. (34) and uses the printed coefficients in constant, linear and quadratic order.

$$

x=\frac{cM_{\mathrm{Zr}}}{cM_{\mathrm{Zr}}+(1-c)M_U},\qquad
k_0=17.5\frac{1-2.23x}{1+1.61x}+0.0154\,T\frac{1+0.061x}{1+1.61x}+9.38\times10^{-6}T^2.

$$

**Porosity and infiltration.** The `porosity` block uses $\phi=\eta_\gamma$ and $\eta_\alpha+\eta_\beta=1-\phi$. The porosity ramp ends at 1 at.% burnup. Local porosity $P$ still changes with the phases. `sodium_infiltration` then raises the empirical sodium level $P_{\mathrm{Na}}$ to its target at 1.5 at.%.

$$

P=\min\!\left(1,\frac{B}{0.010}\right)(0.13+0.27\phi),\qquad
P_{\mathrm{Na}}=p\min\!\left(1,\max\!\left(0,\frac{B-0.010}{0.005}\right)\right).

$$

**Effective conductivity.** Only `sodium_conductivity` converts temperature to degrees Celsius. `sodium_correction` uses the sodium level directly in Eq. (31). The `conductivity` block then supplies $k$ to `ADHeatConduction`. `heat_source` supplies $\dot q$ to `ADMatHeatSource`.

$$

\begin{aligned}
\theta &= T-273.15,\qquad k_{\mathrm{Na}}=93-0.0581\,\theta+1.173\times10^{-5}\theta^2,\\
\lambda &= k_{\mathrm{Na}}/k_0,\qquad
P_c=1-\frac{3P_{\mathrm{Na}}}{1-P}\frac{1-\lambda}{1.163+1.837\lambda},\\
k &= P_c(1-P)^{1.5}k_0 .
\end{aligned}

$$

There is no additional pore multiplier on the sodium level and no sodium transport equation. Sodium affects Zr only through the heat solution and the resulting phase and transport changes.

### Free energies, partition and mobilities

The free-energy densities $f_i$ are the simplified Part 1 functions. A prime denotes differentiation with respect to the phase composition. The nonlinear interpolation $h$ enters the KKS equations. The physical phase fraction $\phi$ enters Eq. (33). The split Cahn–Hilliard kernels conserve Zr with total flux $J$, and the Allen–Cahn kernels evolve $\phi$.

$$

\begin{aligned}
h(\phi)&=\phi^3(6\phi^2-15\phi+10),\\
c&=(1-h)c_{\alpha\beta}+h c_\gamma,\qquad w=f'_{\alpha\beta}=f'_\gamma,\\
J&=-M_c\,\nabla w+M_T\,\frac{\nabla T}{T},\\
\eta_\beta&=\frac{1-\phi}{2}\left[1+\tanh\left(\frac{T-935.15}{2}\right)\right],\qquad
\eta_\alpha=1-\phi-\eta_\beta .
\end{aligned}

$$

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

[`kinetics.i`](inputs/kinetics.i) keeps the shared gamma multiplier in both fluxes and the Part 1 thermal term $\beta_U Q_U^*-\beta_{\mathrm{Zr}}Q_{\mathrm{Zr}}^*$. Jung prints a sum in Eq. (18), temperature-only mobilities in Eqs. (19)–(20) without numerical prefactors in Table 3, and no explicit divisor in Eq. (13). The [Step 2.2 analysis](../step2_2_k0/ReadMe.md) also documents the difference between the SGTE $T\ln T$ terms and [Jung’s Appendix, p. 9](../../../../doc/paper_Jung_2025#page=9). These choices limit how closely we can reconstruct the transport calculation. We kept all these inputs fixed for DP-11.

We keep the Part 1 warm-side beta convention and symmetric barrier $g=\phi^2(1-\phi)^2$. The [source notes in the plan](../../../../doc/Plan_v1.md#42-jung-source-interpretations) explain the sign and barrier differences from Jung’s printed Eqs. (3)–(4) and (8). Reversing the phase-switch sign would exchange the labels but leave the equality temperature unchanged.

## 3. Reading and comparing Fig. 4

[Original JPEG](reference/jung_fig4.jpg) · [Calibration and exclusions](reference/fig4_digitization.json) · [Extraction overlay](reference/fig4_digitization_overlay.png) · [Measurement coordinates](reference/fig4_pie.csv)

Fig. 4 is the second embedded image on [PDF page 6](../../../../doc/paper_Jung_2025#page=6). Its frame extends beyond the labeled ticks. The six horizontal ticks are at pixels 94.5, 241, 387.5, 534, 680.5 and 827.5. Both vertical scales are fractions, with ticks at 596, 491.5, 387, 282.5, 178 and 73.5 pixels. Coordinates start at the upper left.

$$

u=\frac{x_{\mathrm{px}}-94.5}{733},\qquad
y=\frac{596-y_{\mathrm{px}}}{522.5},\qquad r=Ru .

$$

- **Predictions.** For each color, retain the center of the longest vertical stroke in each usable column. Use visible windows for black Zr to avoid the PIE squares. Omit zone lines, overprinted parts of the alpha trace and fragments shorter than four columns. Every break remains a separate segment. A two-pixel reading uncertainty corresponds to about 0.0027 in radius and 0.0038 in fraction. Steep transitions can be less certain. The slight excursions of extracted phase values beyond 0 or 1 are retained.
- **PIE points.** Jung credits Chang et al. (1994), *Integral Fast Reactor Program annual progress report, FY 1994*, Fig. II.3. We read candidate centers of the approximately 14-pixel black squares, using visible corners for touching symbols. For each direction, the contrast of the two inner and outer pixel strips must expose at least three pixels of one edge. This image mask excludes eight ambiguous candidates. The remaining 77 points are a resolved subset. Touching symbols can carry about three pixels of uncertainty. Neither layer uses PALM data for selection.
- **Differences.** Interpolate each source segment and the model at the union of their knots. Integrate the squared linear differences over only the common visible intervals $D$. For the measurements, evaluate the model once at each retained radius. Distinguish this unweighted radial comparison from the cylindrical mean used for inventory.

$$

\Delta y=y_{\mathrm{PALM}}-y_{\mathrm{Fig.\,4}},\qquad
E_{\mathrm{radial}}=\sqrt{\frac{\int_D(\Delta y)^2\,\mathrm du}{\int_D\mathrm du}},\qquad
E_{\mathrm{PIE}}=\sqrt{\frac{1}{77}\sum_{j=1}^{77}[c_{\mathrm{PALM}}(u_j)-c_j]^2}.

$$

The first links give original coordinates and the last links give the complete signed differences. All values are fractions.

| Quantity | Pixels sampled | Segments | Radial coverage | Minimum difference | Maximum difference | Radial RMS |
|---|---:|---:|---:|---:|---:|---:|
| [Zr](reference/fig4_c.csv) | 371 | 12 | 48.98% | −0.5162 | +0.1993 | [0.2382](results/fig4_c_comparison.csv) |
| [Gamma](reference/fig4_phi.csv) | 721 | 3 | 97.95% | −0.9143 | +0.3800 | [0.2743](results/fig4_phi_comparison.csv) |
| [Alpha](reference/fig4_eta_alpha.csv) | 382 | 4 | 51.57% | −0.6013 | 0.0000 | [0.3111](results/fig4_eta_alpha_comparison.csv) |
| [Beta](reference/fig4_eta_beta.csv) | 706 | 5 | 95.63% | −0.3456 | +0.9124 | [0.3068](results/fig4_eta_beta_comparison.csv) |

The [PIE residuals](results/pie_comparison.csv) have a mean signed difference of +0.03427 and pointwise RMS of 0.14844. The visible black stroke covers 61.48% of the disk area. Its gaps prevent a reliable estimate of the full initial inventory from Fig. 4 alone. The [three extracted phase fractions](results/source_phase_sum.csv) share 367 sampled columns. The median absolute departure of their sum from unity is 0.00287, with a larger departure of 0.02775 at the steep transition near pixel 609.

### Where the profiles differ

| Feature | PALM | Jung Fig. 4 |
|---|---|---|
| First visible Zr reading at 0.01569 | 0.65357 | 0.48708 |
| First outward descending gamma crossing at 0.75 | 0.42905, bracket 0.429–0.430 | 0.50696, bracket 0.50682–0.50819 |
| Alpha/beta equality with nonzero non-gamma fraction | 0.82531, bracket 0.825–0.826 | Obscured between 0.68963 and 0.69372 |
| Interior Zr minimum | 0.01272 at 0.443 | About 0.014–0.018 on the visible floor |
| Zr at 0.95 | 0.21174 | 0.01627 |
| Zr at the last shared point, 0.99932 | 0.01714 | 0.01627 |

Positions are normalized radii. The paper’s zone lines at 0.52046 and 0.72237 are separate annotations. The gamma and alpha/beta markers above are determined from the curves. All brackets, other local minima and source gaps are retained in [`summary.json`](results/summary.json) and [`verification.json`](results/verification.json).

![The interior trough and outer surface region, with independently resolved Zr strokes and PIE markers](results/depletion.png)

**Interior.** At the calculated trough, Fig. 4 still gives 0.52632. The signed difference there is −0.51360. The visible floor in the image spans 0.64598–0.67326 and 0.68827–0.69509, using two vertical pixels around the lowest visible interior reading. The obscured interval prevents assigning one exact minimum. On the warm side of the model’s alpha/beta equality, $c<0.23$ over 0.41859–0.76279, a width of 0.34420. The source has visible level crossings near 0.56721 and 0.71803. The second lies beyond the source phase equality. No continuous source width is inferred across the masks.

**Surface.** The outer decline occurs later in PALM. The difference at 0.95 is +0.19547 although the two curves nearly coincide at the last visible point. PALM gives 0.01713 at the surface itself.

## 4. Why the phase crossing is difficult to reproduce

The largest question is why alpha and beta become equal so much farther out in PALM. Jung’s Eq. (3) places their equality at approximately 935 K. PALM uses 935.15 K. At the observed crossing bracket the [calculated temperature](results/final_profile.csv) is 952.2–952.6 K. Fig. 4 contains no temperature readings, so the following is an independent implication of the **assumed steady heat model**.

Let $u_*$ be the crossing position, $T_*$ the transition temperature and $Q=23075\,\mathrm{W/m}$ the final linear power. Integrating the heat equation from that radius to the surface gives the harmonic mean conductivity required in the outer annulus, weighted by radius.

$$

T_*-T_s=\frac{Q}{2\pi}\int_{u_*}^{1}\frac{u}{k(u)}\,\mathrm du,\qquad
k_{\mathrm{required}}=\frac{Q(1-u_*^2)}{4\pi(T_*-T_s)}.

$$

**How conductive could the annulus be?** Between 910 and 935.15 K, the dense correlation is greatest at zero Zr and the highest temperature, giving 40.1042 W/(m·K). Sodium is most conductive at 910 K, giving 60.7564 W/(m·K). The minimum saturated porosity is 0.13. Combining these independent extrema deliberately overestimates the conductivity available to carry heat.

For fixed porosity, let $z=k_0$, $K=k_{\mathrm{Na}}$ and $A=3p/(1-P)$. Dividing the corrected law by the positive porosity factor gives $F(z)=z+Az(K-z)/(1.163z+1.837K)$. On $0<z\le K$ the derivative decreases to $1-p/(1-P)>0$ at $z=K$. The correction increases with $K$, and both contributions to $k$ decrease as $P$ increases. Thus the substitutions give an upper bound of **33.2761 W/(m·K)** at 5% sodium.

$$

u_*\ge\sqrt{1-\frac{4\pi k_{\max}(T_*-T_s)}{Q}}=0.73772 .

$$

![Phase crossing bracket and the annulus conductivity required by the steady heat balance](results/crossing_bound.png)

The outer edge of the observed bracket requires 37.87 W/(m·K). Even moving it outward by two more pixels to 0.69645 requires **37.60 W/(m·K)**. With 935 K instead of 935.15 K the lower bound on the crossing radius becomes 0.73960. [The calculation](results/crossing_bound.csv) uses no fitted Zr profile and makes no assignment inside a masked region.

This rules out explaining the crossing solely by changing the Zr distribution or transport duration **while keeping the steady source, surface condition, transition temperature and conductivity model fixed**. It cannot identify which assumption differs from the authors’ calculation. Step 2.4 also found a [conductivity discrepancy at published DP-81 states](../step2_4_sodium/results/fixed_state_comparison.png). DP-11 lacks the thermal curves needed to repeat that direct test. The authors’ material implementation, actual simulation time, power history and exported DP-11 fields would help resolve the remaining differences.

## 5. Calculated thermal fields and matched controls

![PALM temperature, conductivity, phase-dependent porosity and sodium multiplier for wet and dry DP-11](results/thermal_profiles.png)

At the center the final porosity is 0.4000 and the sodium multiplier is 1.07339. The dense conductivity of 19.536 W/(m·K) becomes 9.746 W/(m·K) after both corrections. At the surface the corresponding porosity, multiplier and conductivity are 0.14604, 1.02474 and 31.294 W/(m·K). The area-mean porosity is 0.25973.

| Burnup in at.% | Time in s | Center Zr | Center K | Center conductivity in W/(m·K) | Center porosity | Center multiplier |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0.23000 | 971.42 | 33.346 | 0 | 1 |
| 1 | 6543360 | 0.35330 | 1013.57 | 14.116 | 0.4000 | 1 |
| 1.5 | 9815040 | 0.41035 | 1007.46 | 13.783 | 0.4000 | 1.05201 |
| 7.7 | 50383872 | 0.65373 | 1002.28 | 9.746 | 0.4000 | 1.07339 |

[Time history](results/history.png) · [Four saved profiles](results/burnup_profiles.csv) · [Final component fluxes](results/final_flux.csv)

The duration test uses 25191936 s with ramp endpoints 3271680 and 4907520 s. We added two matched controls to compare both pins on the same basis. The dry case sets the target to zero. The inventory case uses 0.225, motivated by the [DP-81 source inventory](../step2_4_sodium/ReadMe.md#7-two-physical-assumptions-and-what-remains-unknown). This value is a sensitivity assumption for DP-11. All other inputs stay fixed.

| Run | Center Zr | Center K | Center conductivity in W/(m·K) | Gamma edge | Trough position | Zr curve RMS | PIE point RMS |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Baseline](results/summary.json) | 0.65373 | 1002.28 | 9.746 | 0.4290 | 0.443 | 0.2382 | 0.1484 |
| [Dry](results/sensitivity/dry/summary.json) | 0.67316 | 1006.90 | 8.824 | 0.4383 | 0.452 | 0.2336 | 0.1467 |
| [Half duration](results/sensitivity/half_time/summary.json) | 0.53938 | 1001.22 | 11.612 | 0.4374 | 0.451 | 0.2320 | 0.1194 |
| [Initial Zr 0.225](results/sensitivity/inventory/summary.json) | 0.65117 | 1001.40 | 9.776 | 0.4228 | 0.437 | 0.2444 | 0.1514 |

The dry and Baseline histories coincide through the start of infiltration within roundoff. At the dry final fields, turning on sodium increases center conductivity by 0.65893 W/(m·K). Allowing the fields to change adds another 0.26241 W/(m·K). The [radial decomposition](results/dry_comparison.csv) evaluates these two changes in that order.

Halving the duration has the largest effect on center Zr. The interior minimum shifts only from 0.443 to 0.451. The surface and phase discrepancies remain. [Sensitivity profiles](results/sensitivity_comparison.png) and the [two-pin table](results/two_pin_response.csv) show the comparisons at fixed final burnup.

## 6. Numerical checks

Jung specifies 1000 elements and adaptive implicit stepping. Following [the plan’s numerical controls](../../../../doc/Plan_v1.md#42-jung-source-interpretations), PALM uses BDF2, Newton iteration and MUMPS. The main first step is 10 s and the cap is 100000 s. Solver tolerances `nl_rel_tol=1e-9` and `nl_abs_tol=1e-11` control Newton iteration.

The first four rows vary a single control. Paired refinement uses 2000 elements, a 5 s first step and a 50000 s cap. All differences are variant minus main on the union of the meshes. Maxima give absolute radial differences.

| Change | Accepted steps | Center Zr change | Zr RMS | Max Zr | Max K | Max conductivity in W/(m·K) | Max gamma |
|---|---:|---:|---:|---:|---:|---:|---:|
| [500 elements](results/sensitivity/mesh_500/summary.json) | 564 | +0.00000626 | 0.0007741 | 0.025050 | 0.002198 | 0.3968 | 0.00529 |
| [2000 elements](results/sensitivity/mesh_2000/summary.json) | 640 | −0.00000178 | 0.0002112 | 0.011308 | 0.000854 | 0.1800 | 0.00198 |
| [50000 s cap](results/sensitivity/time_half/summary.json) | 1046 | −0.00000218 | 0.0000034 | 0.000027 | 0.000035 | 0.0009 | 0.00003 |
| [25000 s cap](results/sensitivity/time_quarter/summary.json) | 2050 | −0.00000278 | 0.0000043 | 0.000036 | 0.000049 | 0.0012 | 0.00004 |
| [Paired refinement](results/refinement/summary.json) | 1060 | −0.00000381 | 0.0002110 | 0.011280 | 0.000880 | 0.1795 | 0.00199 |

[Refinement plots](results/refinement_comparison.png) · [Paired differences](results/refinement_comparison.json) · [Refined Fig. 4 comparison](results/refinement/comparison.png)

The largest paired Zr change occurs at $u=0.4185$ on the steep inner gradient. The two time-cap RMS differences do not decrease monotonically. These tests describe sensitivity at the chosen settings. They do not establish a convergence order.

- **Completion.** The main run took 591 accepted steps. The dry and inventory runs each took 591 and the half-duration run took 354. All nine cases reached their four scheduled times without cutbacks. The serial logs contain OPAL/PMIx socket warnings. The runner checks accepted attempts, file hashes, final time and final profile.
- **Inventory.** The axisymmetric mean is $\bar c=2\int_0^1u\,c(u)\,\mathrm du$. Its largest absolute drift was $2.84\times10^{-15}$ or less. Across all saved states, total Zr ranged from 0.01135 to 0.67316 and gamma fraction from 0.00952 to 0.999999. No transient phase overshoot occurred. We stored raw fields without clipping. Both phase compositions remained inside the logarithm domain and all conductivity denominators stayed positive.
- **Heat.** At zero burnup the uniform-composition integral is $\int_{T_s}^{T(r)}k_0(c_0,\tau)\,\mathrm d\tau=\dot q(R^2-r^2)/4$. The largest absolute discrepancy across fresh solves was 0.000328 K. [Heat balance](results/heat_balance.csv) uses two Gauss points per element with the cylindrical weight. The largest difference between the discrete surface reaction and integrated power was $6.96\times10^{-8}\,\mathrm{W/m}$. The final Baseline reaction is 23075.00 W/m. The one-sided gradient estimate is 23064.25 W/m and retains spatial discretization error. Conductivity over accepted states ranged from 8.824 to 33.660 W/(m·K). Reconstructed conductivity means differed from the compiled values by at most $2.71\times10^{-13}\,\mathrm{W/(m\,K)}$.
- **KKS.** We integrated each constraint against the linear basis functions and divided by weighted nodal volume, with an additional $R_gT/V_m$ scale for the two potential residuals. At positive-time checkpoints the maxima were $1.29\times10^{-11}$ for partition, $2.25\times10^{-10}$ for equal potentials and $4.15\times10^{-14}$ for the definition of $w$. Pointwise discrepancies reached 0.001032 in partition and 32.02 J/mol in potential. The finite element equations enforce weighted integrals. The [checkpoint summary](results/summary.json) distinguishes these from the initial nodal solve.

## 7. Script reference

Run all commands from `palm/problem/uzr/p2_jung/step2_5_dp11/`. The `analysis` conda environment uses Python 3.11, NumPy, Pillow and Matplotlib. Extraction needs Poppler’s `pdfimages`. The `moose` environment uses `../../../../palm-opt`, MOOSE commit `832d6f35e1`, PETSc 3.23.0 and MUMPS. The flux calculation reads the [Step 1.2 gamma mobility library](../../p1_hirschhorn/step1_2_gamma_kinetics/scripts/gamma_mobilities.py). Keep the saved Part 1 and Step 2.4 profiles available for the two-pin analysis.

**To redraw the plots from saved data**, run just `conda run --no-capture-output -n analysis python -B scripts/plot.py`.

### Full workflow in order

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --jobs 9
conda run --no-capture-output -n analysis python -B scripts/checks.py
conda run --no-capture-output -n analysis python -B scripts/analyze.py
conda run --no-capture-output -n analysis python -B scripts/two_pin.py
conda run --no-capture-output -n analysis python -B scripts/plot.py
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v
```

The Baseline lives in `results/`, paired refinement in `results/refinement/` and the seven additional cases in `results/sensitivity/<case>/`. Each command updates its own outputs. Skip extraction if the reference has not changed. The solver logs, Exodus files, raw `dp11_profile_*.csv` files and caches remain local and are ignored by Git. A checkout with the saved analysis tables supports plotting. Repeating the full analysis requires the raw solver files.

| Program | Inputs, role and outputs | Command and options |
|---|---|---|
| [`scripts/digitize.py`](scripts/digitize.py) | Reads page 6 of `../../../../doc/paper_Jung_2025` and the image windows and candidate centers in the program. Writes the JPEG, four stroke tables, one PIE table and provenance JSON to `reference/`. | First command. No flags. |
| [`scripts/run.py`](scripts/run.py) | Runs `inputs/heat_check.i`, calls `thermodynamics.prepare`, then runs `step2_5.i`. Records solver commands, settings, hashes, logs, CSVs and Exodus files. Its `accepted(log)` function also checks retry sequences in `diagnostics.py`. | Second command. Default `--jobs 1`. Other positive values run independent serial jobs concurrently. `--checks-only` stops after the fresh solves. Case and mesh choices follow below. |
| [`scripts/checks.py`](scripts/checks.py) | Reads all nine fresh solves and the stored Fig. 4 coordinates. Writes `heat_checks/fresh_comparison.csv` per case and `verification.json`, `source_phase_sum.csv` and `crossing_bound.csv` in `results/`. | Third command. No flags. Can run after fresh solves alone. |
| [`scripts/analyze.py`](scripts/analyze.py) | Reads raw runs, case metadata, logs and reference coordinates. Writes histories, heat balance, fluxes, final and checkpoint profiles, prediction and PIE residuals, response tables, dry comparison and numerical differences. | Fourth command. `--mesh main` processes the main and seven additional cases. `--mesh refinement` processes the finer Baseline. Default `--mesh both` also computes paired differences. |
| [`scripts/two_pin.py`](scripts/two_pin.py) | Reads Steps 1.8, 1.9, 2.4 and 2.5 final profiles and Part 2 case summaries. Checks shared inputs and writes `two_pin_profiles.csv`, `two_pin_response.csv` and `two_pin_comparison.json` with hashes and profile differences. | Fifth command. No flags. Run after the main analysis. |
| [`scripts/plot.py`](scripts/plot.py) | Reads saved source and analysis tables. Writes the extraction overlay in `reference/` and PNG/PDF pairs in `results/`. Uses `.cache/matplotlib/`. | Sixth command. `--reference-only` draws just the extraction overlay. `--main-only` skips refinement figures. |
| [`tests/test_model.py`](tests/test_model.py) | Checks material limits, timing, KKS, extraction gaps, PIE, crossing bound, inventory, power, shared inputs and saved comparisons. Prints the test report. | Seventh command after processing both meshes. |

`--case all` and `--mesh both` are the runner defaults. `--case principal` selects `baseline`. It accepts either `--mesh main` or `--mesh refinement`. `--case sensitivity` selects `dry`, `inventory`, `half_time`, `mesh_500`, `mesh_2000`, `time_half` and `time_quarter`. These use the main directory layout only. Each individual name is also valid. `half_time` changes duration, whereas `time_half` changes only the step cap.

For example, repeat the half-duration case with the following command. The [recorded command](results/sensitivity/half_time/dp11_command.json) shows how the runner changes `end_time_value` and `Outputs/csv/sync_times` together. After a rerun, refresh the analysis and figures using commands three through six.

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --case half_time --mesh main
```

### Preparation and library interfaces

The second example rewrites the Baseline initialization using its saved heat solution. The other commands print values.

```bash
conda run --no-capture-output -n analysis python -B scripts/heat.py
conda run --no-capture-output -n analysis python -B scripts/thermodynamics.py --case baseline --mesh main
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from comparison import image_markers; print(image_markers())"
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import completed; print(completed('baseline','main')[2])"
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.4,.5,950.))"
```

| Module | Inputs, API and side effects | Callers |
|---|---|---|
| [`scripts/heat.py`](scripts/heat.py) | `controls(case,mesh)`, `times(case)`, `directory(case,mesh)` and `target(case)` define cases. `materials(case,c,t,phi,b)` returns the heat properties. `homogeneous_profile(r,p,b,c)` inverts the dry heat integral. Also supplies file I/O and hashes. Running it prints fresh center temperatures. | Workflow programs, comparison, diagnostics and tests |
| [`scripts/thermodynamics.py`](scripts/thermodynamics.py) | `prepare(case,mesh)` reads `heat_checks/fresh_profile_0001.csv` and `fresh.csv`, solves `partition(c,phi,t)` and writes `paper_initial.csv`, `initial_conditions.csv` and `initialization.json`. Optional `--case` accepts one case name, default `baseline`. `--mesh` accepts `main` (default) or `refinement` for the Baseline. | `run.py` calls preparation. Analysis, kinetics, diagnostics and tests use energies or switches. |
| [`scripts/comparison.py`](scripts/comparison.py) | `reference(field)` reads validated coordinates. `image_markers()`, `regions` and `metrics` return locations, coverage and radial statistics. `compare_raster` writes the signed comparison table for each field. | `checks.py`, `analyze.py`, `two_pin.py`, `plot.py` and tests |
| [`scripts/diagnostics.py`](scripts/diagnostics.py) | `completed(case,mesh)` checks solver logs, hashes and scheduled times. `snapshot` reads one raw profile. `heat_balance` and `kks_checks` return reconstructed residuals and integrals. | `analyze.py` and tests |
| [`scripts/kinetics.py`](scripts/kinetics.py) | `evaluate(ca,cg,phi,t)` returns mobilities. `flux_table(data)` returns chemical and thermal contributions at both Gauss points of each element. Positive flux is outward. | `analyze.py` writes the returned array to `final_flux.csv`. |
