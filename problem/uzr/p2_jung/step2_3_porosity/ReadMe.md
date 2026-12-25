# Step 2.3 — DP-81 porosity without sodium

**Increasing constant porosity from 0% to 30% raised the calculated center temperature by 40.79 K and the center Zr atom fraction from 0.2602 to 0.5099.** At 30% the Zr-depleted region starts closer to the center than in Jung’s Fig. 5a.

**We could not reproduce the four constant-porosity cases in Fig. 5 quantitatively.** The calculated center temperatures exceed the values in Fig. 5b by 14.12 to 25.63 K. An [independent heat calculation](#5-why-the-temperature-profiles-differ) traces much of the difference to conductivity. The published conductivity explains the published temperature. Even at Jung’s own composition and temperature, the dry equation gives substantially lower conductivity. The specific reason for that discrepancy remains unresolved.

[Combined figure (PDF)](results/comparison.pdf) · [Five cases in numbers](results/response.csv) · [Dry phase-dependent result](results/phase_comparison.png) · [Commands](#8-script-reference)

![DP-81 Zr fraction, temperature, conductivity and gamma fraction against all four dashed curves in Jung Fig. 5](results/comparison.png)

Solid curves show PALM and dashed curves show Jung’s predictions. Each color denotes one constant porosity. The squares are measurements. For separate views, open [0%](results/dense/comparison.png), [10%](results/p10/comparison.png), [20%](results/p20/comparison.png) or [30%](results/p30/comparison.png). In those four figures blue denotes PALM and red denotes Jung.

## 1. What changes from Step 2.2

[Step 2.2](../step2_2_k0/ReadMe.md) calculated the dense conductivity from composition and temperature. [Step 2.3 of the project plan](../../../../doc/Plan_v1.md#step-23--porosity-without-sodium) adds the effect of pores on heat flow. The same heat source must be conducted through fuel with lower conductivity. The resulting temperature and temperature gradient affect phase equilibrium, diffusion and thermal migration of Zr.

The source is [Jung et al. (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*](../../../../doc/paper_Jung_2025), Annals of Nuclear Energy 224, 111679. [Page 5](../../../../doc/paper_Jung_2025#page=5) gives the heat and porosity laws. [Page 6](../../../../doc/paper_Jung_2025#page=6) describes the cases. [Figure 5 on page 7](../../../../doc/paper_Jung_2025#page=7) gives the comparison data.

| Run | Fuel porosity $P$ | Purpose |
|---|---|---|
| `dense` | 0 throughout | Repeat Step 2.2 with the new input. Red dashed curves. |
| `p10`, `p20`, `p30` | 0.10, 0.20, 0.30 respectively from initialization | Isolate the constant-porosity effect. Blue, green and orange dashed curves, respectively. |
| `phase` | Initially zero, then dependent on local phase and burnup | Isolate phase feedback and supply a dry control for Step 2.4. |

Sodium infiltration $P_{\mathrm{Na}}$ is zero in all five runs. Jung describes both constant cases and a ramp. Applying the constants immediately and assuming dry pores for the dashed curves are choices in the plan. The paper does not specify their sodium histories. The **solid black prediction** in Fig. 5 is the phase-dependent Baseline with 5% sodium. It belongs to Step 2.4. There is no published dry phase-dependent curve in this figure.

## 2. Model, data and input files

### Porosity and conductivity

Let $c$ be the total Zr atom fraction, $T$ the temperature in kelvin, $\phi=\eta_\gamma$ the gamma phase field and $B$ the fractional burnup. Jung cites DP-81 porosities of 40%, 15% and 27% in the central, intermediate and outer zones, respectively, from Yacout et al. (1996) and Yun et al. (2014). Equation (33) approximates that distribution with two phase coefficients, 0.40 for gamma and 0.13 for the combined alpha/beta phase. PALM uses $\eta_\alpha+\eta_\beta=1-\phi$.

$$

s_P(B)=\min\!\left(\frac{B}{0.010},1\right),\qquad
P_{\mathrm{phase}}=s_P(B)\,[0.40\phi+0.13(1-\phi)]=s_P(B)(0.13+0.27\phi).

$$

Only the multiplier saturates at 1 at.% burnup. The local phase fractions continue to change. In the constant cases the specified value replaces this entire expression. There is no pore evolution equation, change to the fuel radius, correction to Zr inventory or direct multiplier on diffusivity.

[Heat parameters](inputs/heat_parameters.i) set the U and Zr molar masses to 238.02891 and 91.224 g/mol, following the [project conductivity convention](../../../../doc/Plan_v1.md#41-jung-conductivity-porosity-and-sodium-formulas). We interpret Jung’s Eqs. (34)–(35) using normalized molar amounts. The Zr mass fraction $x$ at $c=0.23$ is 0.102718. The Pu mass fraction is zero.

$$

x=W_{\mathrm{Zr}}=\frac{cM_{\mathrm{Zr}}}{cM_{\mathrm{Zr}}+(1-c)M_U},\qquad
k_0(c,T)=17.5\frac{1-2.23x}{1+1.61x}
+0.0154\,T\frac{1+0.061x}{1+1.61x}+9.38\times10^{-6}T^2.

$$

Equation (27) numbers the coefficients differently from Eqs. (28)–(30). We use the three printed values in constant, linear and quadratic order. Conductivity is in W/(m·K). Zero sodium gives $P_c=1$ in Eq. (31). Thus Eq. (26) gives

$$

k(c,T,P)=k_0(c,T)(1-P)^{1.5}.

$$

In [`heat_materials.i`](inputs/heat_materials.i), `dense_conductivity` computes `k0` from `c` and `T`. The `porosity` block reads `phi` and `B` or selects `fixed_porosity`. The `conductivity` block combines the two properties into `k` for `ADHeatConduction`. The `same_state_ratio` block records `k/k0` at the **same** composition and temperature. Dividing by a different run’s conductivity would mix the pore effect with changes in composition and temperature.

### Geometry, heating and initial fields

| Quantity | Value | Source |
|---|---|---|
| Fuel radius $R$ and normalized radius $u$ | 2.17 mm, $u=r/R$ | Jung, pp. 5–6. One axisymmetric radial line. |
| Surface temperature $T_s$ | 900 K | Jung, p. 5, DP-81 |
| Fresh linear heat generation rate $q'_0$ | 24000 W/m | Jung, p. 5, DP-81 |
| Final local burnup $B_{\mathrm{end}}$ | 0.036 or 3.6 at.% | Jung, p. 5 |
| Duration $t_{\mathrm{end}}$ | 24537600 s or 284 effective full-power days | PALM assumption using the experimental time to peak burnup cited by Jung from Hofman et al. (1996). Jung describes a shorter simulation on p. 6 without giving its duration. |
| Initial Zr atom fraction $c_0$ | 0.23 | Jung, p. 6, text. The [Step 2.2 reading of Fig. 3a](../step2_2_k0/reference/fig3a_c.csv) is 0.225019. |
| Initial gamma fraction and linear temperature guess | $\phi_0=0.5-0.1u,\quad T_{\mathrm{lin}}=(990-90u)\,\mathrm K$ | Jung, p. 6, Fig. 3a and accompanying text |

Following Jung’s Eq. (36), `heat_source` supplies uniform volumetric heating to `ADMatHeatSource`. The fixed disk area converts W/m to W/m³. Burnup reduces power once, to 23136 W/m at the end. PALM uses quasi-steady heat flow at each transport step because Eq. (25) lacks a complete transient property set in the paper.

$$

B=0.036\,\frac{t}{t_{\mathrm{end}}},\qquad
\dot q=\frac{q'_0(1-B)}{\pi R^2},\qquad
\frac{1}{r}\frac{\partial}{\partial r}\left(rk\frac{\partial T}{\partial r}\right)+\dot q=0.

$$

At the center $\partial T/\partial r=0$ and at the surface $T=T_s$. Both ends have zero total Zr flux and zero normal phase gradient. The [coupled input](step2_3.i) updates burnup at the start of each time step.

1. Set Jung’s initial fields as prescribed above. The preparation program records these fields in [`paper_initial.csv`](results/paper_initial.csv).
2. Solve [`heat_check.i`](inputs/heat_check.i) at zero burnup with the prescribed composition and phase field held fixed. The linear temperature provides the initial guess. Each porosity gets its own solution.
3. Use that temperature and the prescribed phase field to solve the KKS equations below at each node. [`initial_conditions.csv`](results/initial_conditions.csv) supplies all six fields to `[Functions]` and `[ICs]` in `step2_3.i`. Keeping them together avoids starting a porous case with a dense temperature or an inconsistent phase partition.

### Phase partition and transport retained from Step 2.2

The Kim–Kim–Suzuki (KKS) model gives phase compositions $c_{\alpha\beta}$ and $c_\gamma$ and a common diffusion potential $w$ in J/m³. A prime denotes a derivative with respect to the phase composition. The interpolation $h$ enters the partition, energies and mobilities. Porosity uses $\phi$ directly.

$$

h=\phi^3(6\phi^2-15\phi+10),\qquad
c=(1-h)c_{\alpha\beta}+h c_\gamma,\qquad
w=f'_{\alpha\beta}=f'_\gamma.

$$

The split Cahn–Hilliard kernels conserve Zr with total flux $J=-M_c\,\nabla w+M_T\,\nabla T/T$. The Allen–Cahn kernels evolve $\phi$. The warm-side beta fraction is $\eta_\beta=(1-\phi)[1+\tanh((T-935.15)/2)]/2$ with $T$ in kelvin. Then $\eta_\alpha=1-\phi-\eta_\beta$. The [Part 2 source notes](../../../../doc/Plan_v1.md#42-jung-source-interpretations) explain the warm-side switch and the double well $g=\phi^2(1-\phi)^2$ used in place of the printed forms in Jung’s Eqs. (3)–(4) and (8).

| Physical quantity | Value or prescription | Source |
|---|---|---|
| Free-energy density $f_i$ | $f_{\mathrm{m},i}/V_m$ | [Jung, Eqs. (23)–(24), p. 3](../../../../doc/paper_Jung_2025#page=3), simplified Part 1 form with [SGTE unary functions](../../../../doc/Plan_v1.md#appendix-a-sgte-unary-functions-jmol) |
| Gamma mixing temperature $T_{\mathrm{ref}}$ | 1010 K | Jung, Eq. (24). Unary terms and alpha/beta mixing use local temperature. |
| Gas constant $R_g$ and molar volume $V_m$ | 8.31446261815324 J/(mol·K) and 0.00001249 m³/mol | [Part 1 parameters](inputs/parameters.i) and Jung, Table 2, p. 3 |
| Interface width $l$ and energy $\sigma$ | 500 µm and 0.5 J/m² | Jung, Table 2 |
| Gradient coefficient $\kappa$ and barrier height $W$ | $3l\sigma=0.00075\,\mathrm{J/m},\quad 6\sigma/l=6000\,\mathrm{J/m^3}$ | Jung, Eq. (12) |
| Phase mobility $L$ | $2.5\times10^{-10}\,\mathrm{m^3/(J\,s)}$ | Jung, Table 2 |
| Alpha diffusion prefactor, activation energy and heat of transport | 2.0e−7 m²/s, 170000 and 200000 J/mol | [Jung, Table 3, p. 4](../../../../doc/paper_Jung_2025#page=4) |
| Beta diffusion prefactor, activation energy and heat of transport | 5.7e−5 m²/s, 180000 and 450000 J/mol | Jung, Table 3 |
| Gamma atomic mobilities $\beta_U,\beta_{\mathrm{Zr}}$ | Functions of $c_\gamma$ and $T$ | [Li et al. (2010), Table 2](../../../../doc/paper_Li_2010) via [Step 1.2](../../p1_hirschhorn/step1_2_gamma_kinetics/ReadMe.md) |
| Gamma transport heats for U and Zr | +15060 and −105400 J/mol | [Mohanty et al. (2011), Eq. (3)](../../../../doc/paper_Mohanty_2011), rounded Part 1 values |
| Beta diffusivity and gamma mobility factors | 2.722 and 9.981 | [Hirschhorn et al. (2019), Table 2, p. 7](../../../../doc/paper_Hirschhorn_2019#page=7) |
| Additional beta and gamma thermal factors | 0.617 and 1.395 | Hirschhorn, Table 2. Alpha factors remain 1. |
| Chemical mobility divisor $f_M$ | 5, applied once | [Step 1.8](../../p1_hirschhorn/step1_8_dp81/ReadMe.md), simplified-energy correction |

[`kinetics.i`](inputs/kinetics.i) keeps the shared gamma multiplier in both fluxes and the Part 1 thermal term $\beta_U Q_U^*-\beta_{\mathrm{Zr}}Q_{\mathrm{Zr}}^*$. Jung prints a sum in Eq. (18), temperature-only mobilities in Eqs. (19)–(20) without numerical prefactors in Table 3, and no explicit divisor in Eq. (13). The [Step 2.2 analysis](../step2_2_k0/ReadMe.md) also documents the difference between the SGTE $T\ln T$ terms and [Jung’s Appendix, p. 9](../../../../doc/paper_Jung_2025#page=9). These choices limit how closely we can reconstruct the transport calculation. We kept all these inputs fixed across porosities.

## 3. Reading the paper’s curves

[Source overlay](reference/fig5_digitization_overlay.png) · [Calibration, transforms, masks, hashes and exclusions](reference/fig5_digitization.json) · [Original page as SVG](reference/jung_fig5_page.svg)

The data below come from the vector artwork on page 7. We transformed each path to page coordinates, calibrated each axis from its ticks and selected full-width dashed curves by color. This recovers the path through dash gaps and overlaps. The solver never reads these curves. The counts in the table link to the original and converted coordinates.

| Panel and observable | 0% | 10% | 20% | 30% |
|---|---:|---:|---:|---:|
| [5a, Zr atom fraction](reference/jung_fig5a.png) | [67](reference/fig5a_dense.csv) | [104](reference/fig5a_p10.csv) | [121](reference/fig5a_p20.csv) | [156](reference/fig5a_p30.csv) |
| [5b, temperature in K](reference/jung_fig5b.png) | [71](reference/fig5b_dense.csv) | [82](reference/fig5b_p10.csv) | [63](reference/fig5b_p20.csv) | [78](reference/fig5b_p30.csv) |
| [5c, conductivity in W/(mm·K)](reference/jung_fig5c.png) | [81](reference/fig5c_dense.csv) | [119](reference/fig5c_p10.csv) | [152](reference/fig5c_p20.csv) | [144](reference/fig5c_p30.csv) |
| [5d, gamma fraction](reference/jung_fig5d.png) | [56](reference/fig5d_dense.csv) | [85](reference/fig5d_p10.csv) | [105](reference/fig5d_p20.csv) | [150](reference/fig5d_p30.csv) |

- The numeric scale in Fig. 5a is a fraction despite the at.% label. A difference of 0.01 is one atomic percentage point. We extracted [138 black square centers](reference/fig5a_pie.csv) once, excluding the legend. These are post-irradiation examination (PIE) data from Chang et al. (1994), Fig. II.2 as replotted by Jung.
- Multiply Fig. 5c by 1000 for W/(m·K). The red curve hits the frame at 50 W/(m·K) and $u=0.982497$. Its 13 hidden vertices remain in the CSV with `visible=0`. The shaded strip marks this missing red interval. Other paths end at $u\approx0.998982$. No path is extended to the surface.
- Approximate half-stroke scales are 0.00235 in $u$, 0.0018 in $c$, 0.30 K, 0.15 W/(m·K) and 0.0032 in $\phi$. They describe visual resolution. Extra digits below help trace the calculation.
- The Fig. 5a paths cover 99.80% of the disk area. Their area-weighted means over that area range from 0.22541 to 0.22549. Even filling the entire unresolved annulus with pure Zr would give a full-disk mean below 0.2271. The 0.23 inventory in PALM therefore introduces a separate difference that redistribution alone cannot remove.

## 4. Coupled results at 3.6 at.% burnup

### Changes relative to the dense calculation

These are [1000-element results](results/response.csv). Each change subtracts the calculated dense case. The center temperature rise is $T(0)-T_s$. Conductivities in the table use each run’s final state.

| Case | Center $c$ | Change in $c$ | Center $T$ (K) | Rise (K) | Change in rise (K) | Center $k$ (W/(m·K)) | Center $\phi$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dense | 0.26024 | 0 | 957.52 | 57.52 | 0 | 31.87 | 0.52371 |
| 10% | 0.41287 | +0.15263 | 967.11 | 67.11 | +9.59 | 22.95 | 0.99941 |
| 20% | 0.46751 | +0.20727 | 980.16 | 80.16 | +22.64 | 18.16 | 0.99999 |
| 30% | 0.50988 | +0.24964 | 998.31 | 98.31 | +40.79 | 14.31 | 1.00000 |
| Phase-dependent | 0.51227 | +0.25203 | 993.36 | 93.36 | +35.84 | 11.25 | 1.00000 |

The last two gamma fractions round to 1. The phase-dependent case reaches about 40% porosity in the center but has a lower center temperature than the constant 30% case. Temperature depends on conductivity over the entire heat-flow path.

### Gamma region, interior depletion and surface decline

The [profile definitions in the plan](../../../../doc/Plan_v1.md#62-common-profile-definitions) use the first outward descending $\phi=0.75$ crossing for the central gamma region. The alpha/beta equality occurs at 935.15 K where $1-\phi>0$. Each case has one such equality. A dash denotes an absent central gamma crossing. These are geometric markers.

To separate the interior trough from the surface drop, we select the deepest local minimum inside the alpha/beta equality. We measure depleted width by summing the lengths of intervals with $c<0.23$ inside that same radius. Width and location are in units of $R$. The width depends on the chosen initial fraction. It can shrink while the minimum deepens.

| Case and marker data | Gamma edge | Alpha/beta equality | Interior minimum $c$ | Location $u$ | Width | Width change | Surface $c$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Dense](results/dense/summary.json) | — | 0.6270 | 0.22746 | 0.533 | 0.1599 | 0 | 0.04078 |
| [10%](results/p10/summary.json) | 0.1344 | 0.6931 | 0.22023 | 0.488 | 0.3454 | +0.1856 | 0.03256 |
| [20%](results/p20/summary.json) | 0.3347 | 0.7498 | 0.02010 | 0.346 | 0.3772 | +0.2173 | 0.02580 |
| [30%](results/p30/summary.json) | 0.4496 | 0.7988 | 0.01232 | 0.462 | 0.3295 | +0.1697 | 0.02100 |
| [Phase-dependent](results/summary.json) | 0.3756 | 0.7705 | 0.01437 | 0.389 | 0.3680 | +0.2082 | 0.02742 |

The linked `regions` records preserve the crossing brackets, all local minima and their spans, and every depleted interval. At 30% the calculated interior minimum lies at $u=0.462$, while the [source minimum](results/verification.json) is 0.01422 at $u=0.628$. Similar depths conceal a displacement of 0.166 radii, about 360 µm.

### Differences from Jung’s predictions

| Porosity | Fig. 5a center $c$ | PALM minus Fig. 5a | Fig. 5b center (K) | PALM minus Fig. 5b (K) | Fig. 5d center $\phi$ | Fig. 5d gamma edge | Fig. 5a interior minimum and location |
|---|---:|---:|---:|---:|---:|---:|---|
| 0% | 0.30940 | −0.04917 | 943.40 | +14.12 | 0.51487 | — | 0.24885 at 0.261 |
| 10% | 0.35886 | +0.05401 | 950.54 | +16.57 | 0.57953 | — | 0.16066 at 0.399 |
| 20% | 0.43393 | +0.03358 | 959.92 | +20.24 | 0.71402 | — | 0.02798 at 0.519 |
| 30% | 0.46722 | +0.04266 | 972.68 | +25.63 | 0.99962 | 0.3727 | 0.01422 at 0.628 |

The 10% and 20% calculations develop a gamma-rich center while both corresponding Fig. 5d curves stay below 0.75. [Jung’s discussion of Fig. 5d, p. 7](../../../../doc/paper_Jung_2025#page=7) also reports the absence of a gamma-dominant central zone for the lower porosities. At 30% both curves have one crossing. PALM places it farther out by 0.0769 radii.

We compare piecewise linear profiles on the union of their knots within the visible common interval $D$. The signed differences are PALM minus source. The profile root-mean-square (RMS) uses uniform radial weighting. For the PIE column only, we evaluate the Zr profile at each of the 138 experimental radii and take the ordinary pointwise RMS.

$$

E_{\mathrm{RMS}}=\left(\frac{\int_D (y_{\mathrm{PALM}}-y_{\mathrm{source}})^2\,\mathrm du}{\int_D\mathrm du}\right)^{1/2}.

$$

| Case | Zr fraction | Temperature (K) | Conductivity (W/(m·K)) | Gamma fraction | PIE Zr fraction |
|---|---:|---:|---:|---:|---:|
| 0% | 0.03497 | 10.53 | 9.83 | 0.03994 | 0.14093 |
| 10% | 0.05380 | 12.37 | 8.85 | 0.15837 | 0.11495 |
| 20% | 0.09580 | 14.81 | 7.97 | 0.21888 | 0.10118 |
| 30% | 0.11270 | 18.41 | 6.86 | 0.19406 | 0.08619 |
| Phase-dependent | — | — | — | — | 0.10843 |

## 5. Why the temperature profiles differ

![Dry conductivity at the published composition and temperature and the inward heat calculation](results/fixed_state_comparison.png)

**First, remove the redistribution calculation.** Evaluate the dry equation at the exact same radial states read from Figs. 5a and 5b. This uses the **paper’s** composition and temperature in every row. For example, at the 30% center $c=0.46722$ and $T=972.68\,\mathrm K$ give $k_0=25.17\,\mathrm{W/(m\,K)}$. Multiplying by 0.58566 gives 14.74 W/(m·K). The value 14.31 in Section 4 uses PALM’s own final state.

| Case and data | Imposed $k/k_0$ | Fig. 5c center | Dry center | Dry minus Fig. 5c | Visible radial span above dry upper bound |
|---|---:|---:|---:|---:|---:|
| [0%](results/dense/fixed_state_comparison.csv) | 1.00000 | 39.99 | 29.74 | −10.25 | 90.2% |
| [10%](results/p10/fixed_state_comparison.csv) | 0.85381 | 32.96 | 24.12 | −8.84 | 68.3% |
| [20%](results/p20/fixed_state_comparison.csv) | 0.71554 | 26.20 | 18.56 | −7.63 | 55.6% |
| [30%](results/p30/fixed_state_comparison.csv) | 0.58566 | 21.22 | 14.74 | −6.48 | 46.9% |

All three conductivity columns use W/(m·K). The last column measures where Fig. 5c exceeds even the dry zero-Zr limit at the plotted temperature. For $0\le x\le1$ and positive temperature,

$$

k_0(0,T)-k_0(c,T)=
\frac{x[17.5(3.84)+0.0154(1.549)T]}{1+1.61x}\ge0.

$$

Multiplying by the positive pore factor preserves the bound. Thus a different choice of redistribution time or transport coefficients alone could never recover both the published temperature and conductivity on those intervals with this dry law.

**Next, check heat flow independently.** Integrate the radial balance inward from the last common visible coordinate $u_b$. Both calculations start from the same Fig. 5b value there, 901.270 K for dense fuel and about 900.08–900.12 K for the other curves. This avoids guessing how conductivity behaves beyond the clipped red path.

$$

T(u)=T_{\mathrm{Fig.\,5b}}(u_b)+\frac{23136\,\mathrm{W/m}}{2\pi}
\int_u^{u_b}\frac{v}{k(v)}\,\mathrm dv.

$$

One calculation prescribes Fig. 5c directly. The other fixes Fig. 5a composition and updates the dry conductivity with the computed temperature until the maximum iteration change is below $10^{-10}\,\mathrm K$. Both use trapezoidal integration on 10000 subdivisions plus all available source knots.

| Porosity | Fig. 5b center (K) | From Fig. 5c (K) | From Fig. 5a and dry law (K) | Dry minus Fig. 5b (K) |
|---|---:|---:|---:|---:|
| 0% | 943.399 | 943.422 | 956.935 | +13.535 |
| 10% | 950.540 | 950.544 | 966.901 | +16.361 |
| 20% | 959.921 | 959.931 | 979.784 | +19.863 |
| 30% | 972.680 | 972.690 | 997.938 | +25.258 |

Using Fig. 5c gives center values within 0.023 K of Fig. 5b. The dry equation produces nearly the entire coupled temperature discrepancy even with the paper’s composition held fixed. This locates a mismatch in the conductivity calculation. **We could not identify which expression or material inputs Jung actually used.** The original solver input is unavailable in the project. The [Step 2.2 review](../step2_2_k0/ReadMe.md#4-investigating-the-discrepancy) also examined alternate mass conversions and sodium at zero porosity. No fitting or rescaling was used here. The temperature discrepancy, initial inventory, duration and kinetic choices all complicate attribution of the Zr and phase differences.

## 6. Phase-dependent dry control

![Dry phase-dependent calculation compared with the dense control](results/phase_comparison.png)

![Porosity and center temperature through saturation, with local conductivity ratios](results/porosity_history.png)

| Burnup (at.%) | Time (s) | Center $P$ | Area mean $P$ | Surface $P$ | Center $T$ (K) | Center $c$ |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 | 959.59 | 0.23000 |
| 1 | 6816000 | 0.40000 | 0.28092 | 0.20287 | 996.91 | 0.32532 |
| 1.5 | 10224000 | 0.40000 | 0.27020 | 0.19102 | 995.41 | 0.38718 |
| 3.6 | 24537600 | 0.40000 | 0.26172 | 0.16490 | 993.36 | 0.51227 |

The center temperature peaks at 1 at.% as the ramp reaches unity. The gamma-rich center then retains nearly 40% porosity while the area mean decreases. The 1.5 at.% profile is retained for the later sodium comparison. The dry case has no change in its law at that time.

The [four profiles](results/burnup_profiles.csv) give nodal conductivities reconstructed from the solver fields. In panel C, circles show the imposed factor and lines show the reconstructed ratio. The independent check uses the MOOSE material averages in [`porous.csv`](results/porous.csv) at **every** accepted step. [`porosity_history.csv`](results/porosity_history.csv) records differences from a separate two-point Gauss integration with radial area weighting. Across all cases and meshes the largest absolute differences were $4.39\times10^{-15}$ in mean porosity, $5.22\times10^{-15}$ in mean local ratio and $1.88\times10^{-13}\,\mathrm{W/(m\,K)}$ in mean conductivity.

## 7. Numerical checks and resolution

### Fresh temperature before redistribution

At zero burnup the initial composition and porosity are uniform in each case. An independent calculation inverts the integral below by bisection at each radius.

$$

(1-P_{\mathrm{initial}})^{1.5}\int_{T_s}^{T(r)} k_0(c_0,\theta)\,\mathrm d\theta
=\frac{\dot q(0)}{4}(R^2-r^2).

$$

| Case | Integral center (K) | PALM center, 1000 elements (K) | Largest absolute difference, 1000 / 2000 elements (mK) |
|---|---:|---:|---:|
| Dense and fresh phase-dependent | 959.58504 | 959.58513 | 0.0862 / 0.0232 |
| 10% | 969.45544 | 969.45554 | 0.1001 / 0.0270 |
| 20% | 982.36336 | 982.36348 | 0.1182 / 0.0318 |
| 30% | 999.78845 | 999.78860 | 0.1423 / 0.0383 |

[Fresh profiles and residuals](results/heat_checks/comparison.png) · [Uniform and fixed-state calculations](results/verification.json)

### Mesh and time-step changes

Jung specifies 1000 elements and adaptive implicit stepping. We used linear elements, BDF2, Newton with MUMPS, a 10 s first step and a 100000 s cap. The [refined runs](results/refinement/response.csv) use 2000 elements, 5 s and 50000 s. The comparison changes space and time together. It cannot separate their individual effects. All runs reached 24537600 s with zero cutbacks and saved the four times in Section 6.

Differences below are refined minus main on the fine grid, with linear interpolation of the main profile. The dense controls gave zero differences from Step 2.2 in all four final profiles on the respective meshes.

| Case and differences | Accepted steps, main / refined | Center change in $c$ | Center change in $T$ (mK) | Largest $\lvert\Delta c\rvert$ | Location $u$ | Largest $\lvert\Delta T\rvert$ (mK) |
|---|---:|---:|---:|---:|---:|---:|
| [Dense](results/dense/refinement_comparison.json) | 279 / 525 | −0.00000043 | −0.063 | 0.00041 | 0.9995 | 0.229 |
| [10%](results/p10/refinement_comparison.json) | 285 / 531 | −0.00000165 | −0.084 | 0.00031 | 0.9850 | 0.256 |
| [20%](results/p20/refinement_comparison.json) | 284 / 529 | −0.00000314 | −0.122 | 0.00179 | 0.3360 | 0.376 |
| [30%](results/p30/refinement_comparison.json) | 284 / 528 | −0.00000494 | −0.283 | 0.00411 | 0.4285 | 0.616 |
| [Phase-dependent](results/refinement_comparison.json) | 321 / 551 | −0.00000937 | +0.140 | 0.01462 | 0.3675 | 0.683 |

The largest change occurs in the sharp phase-dependent Zr front. At $u=0.3675$ the interpolated main value is 0.22982 and the refined value is 0.21520. The gamma edge moves from 0.37558 to 0.37560. The local profile is more sensitive than the center value or edge location.

[Refined overlays](results/refinement/comparison.png) · [Radial differences for all cases](results/refinement_comparison.png)

### Conservation and field checks

- **Zr inventory.** The largest drift in $\bar c=2\int_0^1 u\,c(u)\,\mathrm du$ was $1.78\times10^{-15}$ from the initial value 0.23. [Time history](results/thermal_history.csv)
- **Heat balance.** Across all steps the largest absolute differences from scheduled power were $3.13\times10^{-10}\,\mathrm{W/m}$ for the integrated source and $4.72\times10^{-7}\,\mathrm{W/m}$ for the reconstructed surface reaction. The direct surface-gradient estimate uses the last linear element. Its final difference for the phase case is +30.40 W/m on the main mesh and +5.42 W/m on the finer mesh. [Both estimates](results/heat_balance.csv)
- **Field ranges.** Over all stored steps, $\phi$ ranged from 0.09659 to 0.99999814. No phase overshoot occurred and no phase clipping was used. Porosity ranged from zero to 0.399999. Conductivity ranged from 11.25 to 37.57 W/(m·K). Both phase compositions remained inside the logarithm domain, from 0.01115 to 0.01811 for alpha/beta and 0.07863 to 0.68747 for gamma.
- **KKS constraints.** The largest final weak partition residual was $3.48\times10^{-12}$ and the largest final weak equal-potential residual was $1.70\times10^{-10}$. We divide the assembled residuals by nodal volumes, then scale the potential residuals by $R_gT/V_m$. Direct nodal substitution gives different values because the constraints are enforced in weak form. The maximum final nodal potential difference falls from 9.94 to 2.69 J/mol under refinement. Each `summary.json` retains both measures at all four checkpoints.

## 8. Script reference

Run the commands from `p2_jung/step2_3_porosity`. The `moose` environment needs Python, NumPy and the built `../../../../palm-opt` with `ADThermalMigration`. The recorded solver used MOOSE revision `832d6f35e1`, PETSc 3.23.0 and MUMPS. The `analysis` environment used Python 3.11, NumPy, Pillow, Matplotlib and Poppler’s `pdftocairo`. Extraction uses the local PDF. Flux analysis reads the [Step 1.2 mobility module](../../p1_hirschhorn/step1_2_gamma_kinetics/scripts/gamma_mobilities.py). Dense comparisons need both [Step 2.2 final profiles](../step2_2_k0/results/). Tests also read its reference and input files.

### Workflow from the step directory

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py --jobs 5
conda run --no-capture-output -n analysis python -B scripts/checks.py
conda run --no-capture-output -n analysis python -B scripts/analyze.py
conda run --no-capture-output -n analysis python -B scripts/plot.py
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v
```

**To regenerate the figures from saved data**, run only the `scripts/plot.py` command above. Each stage replaces its own outputs. The default phase case uses `results/`. Constants use `results/dense/`, `results/p10/`, `results/p20/` and `results/p30/`. The same structure under `results/refinement/` holds the finer runs.

| Program | Inputs, purpose and outputs | Options and use |
|---|---|---|
| [`scripts/digitize.py`](scripts/digitize.py) | Reads `../../../../doc/paper_Jung_2025` page 7. Writes the SVG, four PNG crops, 16 curve CSVs, one PIE CSV and calibration JSON under `reference/`. | First command above. No flags. Skip for unchanged stored references. |
| [`scripts/run.py`](scripts/run.py) | Runs `inputs/heat_check.i`, calls `thermodynamics.prepare`, then runs `step2_3.i`. Writes case settings, input hashes, commands, solver logs, histories, profiles and Exodus output. | `--case` accepts `phase`, `dense`, `p10`, `p20`, `p30` or `all` (default). `--mesh` accepts `main`, `refinement` or `both` (default). `--jobs` sets concurrent serial processes, default 1. `--checks-only` stops after the fresh heat solves. |
| [`scripts/checks.py`](scripts/checks.py) | Reads the fresh heat solutions for all cases on both meshes and Fig. 5 coordinates. Writes `heat_checks/fresh_comparison.csv` per case, four `fixed_state_comparison.csv` tables and `results/verification.json`. | Third command above. No coupled runs required. No flags. |
| [`scripts/analyze.py`](scripts/analyze.py) | Reads completed histories, profiles, logs, reference files and dense controls. Writes `summary.json`, `response.csv`, histories, selected and final profiles, fluxes, heat balances, source and dense comparisons. | `--mesh main` or `--mesh refinement` analyzes all five cases on one mesh. Default `--mesh both` additionally writes `refinement_comparison.csv` and `refinement_comparison.json` for each case. |
| [`scripts/plot.py`](scripts/plot.py) | Reads saved comparisons, profiles, histories, source crops and coordinates. Writes the extraction overlay to `reference/` and PDF/PNG figures to `results/`. | `--reference-only` creates just the overlay. `--main-only` omits the refined coupled plots and still uses the fresh checks for both meshes. |
| [`tests/test_model.py`](tests/test_model.py) | Checks the dry laws, radial integrals, KKS initialization, marker definitions, source extraction, conservation, material averages and saved comparisons on both meshes. | Last command above. Uses `unittest` and writes its report to the terminal. |

To repeat only the 20% main run, use the following command. It sets `phase_porosity=0` and `fixed_porosity=0.2` for **both** MOOSE inputs. Repeat the analysis and plotting commands after a rerun.

```bash
conda run --no-capture-output -n moose python -B scripts/run.py --case p20 --mesh main
```

Each run stores `heat_checks/fresh.log`, `porous.log` and the exact `*_command.json` files. The serial processes reported OPAL/PMIx socket warnings and some initial runs reported derivative-cache write warnings. All ten coupled histories and corresponding final profiles were complete. Raw `porous_profile_*.csv` files, solver logs, Exodus files and caches are retained locally and ignored by Git. A checkout without those raw files can regenerate plots from the saved tables. Rerun the solver before repeating full analysis in that checkout.

### Preparation and library interfaces

These commands exercise the helpers independently. The preparation command rewrites the specified case’s initialization files. The others print values only.

```bash
conda run --no-capture-output -n analysis python -B scripts/heat.py
conda run --no-capture-output -n analysis python -B scripts/thermodynamics.py --case phase --mesh main
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from comparison import curve; print(curve('p20','T_K')[1][0])"
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import completed; print(completed('phase','main')[2])"
PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from kinetics import evaluate; print(evaluate(.02,.4,.5,950.))"
```

| Module | Interface, inputs and side effects | Callers |
|---|---|---|
| [`scripts/heat.py`](scripts/heat.py) | `porosity(case,phi,b)`, `conductivity(c,t)`, `reduction(p)` and `homogeneous_profile(r,p)` return dry material values and fresh temperatures. `directory(case,mesh)` resolves paths. The module also provides table I/O and hashes. Running it prints analytic center temperatures. | Extraction, preparation, execution, checks, comparison, diagnostics, analysis, plotting and tests |
| [`scripts/thermodynamics.py`](scripts/thermodynamics.py) | `prepare(case,mesh)` reads `heat_checks/fresh_profile_0001.csv` and `fresh.csv`, solves `partition(c,phi,t)` and writes `paper_initial.csv`, `initial_conditions.csv` and `initialization.json`. Optional `--case` selects one case, default `phase`. `--mesh` selects `main` (default) or `refinement`. | `run.py` prepares inputs. `diagnostics.py`, `kinetics.py`, `analyze.py` and tests use energies or switches. |
| [`scripts/comparison.py`](scripts/comparison.py) | `reference(key)` and `curve(case,field)` read and validate source coordinates. `regions` returns markers and inventories. `compare` writes signed profile tables. | `checks.py`, `analyze.py`, `plot.py` and tests |
| [`scripts/diagnostics.py`](scripts/diagnostics.py) | `completed(case,mesh)` verifies hashes, times and logs. `snapshot` reads a raw profile. `heat_balance` and `kks_checks` return reconstructed residuals and area means in memory. | `analyze.py` and tests |
| [`scripts/kinetics.py`](scripts/kinetics.py) | `evaluate(ca,cg,phi,t)` returns mobilities. `flux_table(data)` evaluates chemical, thermal and total fluxes at two Gauss points per element. Positive flux is outward. | `analyze.py` writes the returned array to `final_flux.csv`. |
