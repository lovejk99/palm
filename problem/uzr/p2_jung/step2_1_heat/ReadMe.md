# Step 2.1 — DP-81 heat balance with prescribed conductivity

**Does the conductivity in Jung’s Fig. 5c explain the temperature in Fig. 5b?** For the same line power and 900 K surface, PALM gives a center temperature of **976.65 K for the Baseline** and **943.41 K for zero porosity**. The 33.24 K difference comes from changing the prescribed conductivity profile. In the Baseline, the lower conductivity over much of the inner radius requires a steeper temperature gradient to carry the same heat outward.

[Main input](step2_1.i) · [Figure in PDF](results/comparison.pdf) · [All six runs](results/verification.json) · [Reproduction commands](#6-script-reference)

![Conductivity inputs, calculated and published temperatures, red path clipping and signed temperature differences](results/comparison.png)

Panel A gives the two input profiles. In B, the lines are PALM temperatures and the symbols sample the paper’s predictions. C enlarges the clipped red curve. D shows the differences that are difficult to see in B.

## 1. What this calculation isolates

We use the two **predicted conductivity curves** from [Jung et al. (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*, Fig. 5, PDF p. 7](../../../../doc/paper_Jung_2025#page=7). Each provides a spatially varying coefficient for one steady heat calculation. Only after solving do we use the corresponding predicted temperature as a comparison. The experimental symbols in Fig. 5a are Zr measurements and have no role in this step.

| Case in Jung, Fig. 5 | Input from panel c | Comparison from panel b |
|---|---|---|
| Solid black Baseline, phase-dependent porosity with 5% sodium infiltration | [202 conductivity vertices](reference/fig5c_baseline.csv) | [75 temperature vertices](reference/fig5b_baseline.csv) |
| Dashed red, zero porosity | [81 conductivity vertices](reference/fig5c_zero_porosity.csv) | [71 temperature vertices](reference/fig5b_zero_porosity.csv) |

The [opening of Jung’s Section 4, PDF p. 6](../../../../doc/paper_Jung_2025#page=6) identifies the cases. Their porosity, composition and sodium effects are already present in the supplied conductivity. Applying a second correction would count them twice. This step tests heat balance, units and geometry. Testing the dense-alloy conductivity formula begins in [Step 2.2 of the project plan](../../../../doc/Plan_v1.md#step-22--dense-alloy-without-porosity-or-sodium).

## 2. Model, parameters and sources

The model is a single radial line in an axisymmetric cylinder. Only temperature $T(r)$ is unknown. The [Step 2.1 instructions](../../../../doc/Plan_v1.md#step-21--heat-balance-with-prescribed-conductivity) specify the final burnup state. There is no irradiation duration, transient heat capacity, composition equation or phase equation.

| Physical quantity | Symbol | Value used | Source and purpose |
|---|---|---|---|
| Fuel radius | $R$ | 2.17 mm = 0.00217 m | [Jung, Section 3, p. 5](../../../../doc/paper_Jung_2025#page=5), physical radius and source area |
| Initial linear heat generation rate | $q'_0$ | 24 kW/m = 24000 W/m | Jung, Section 3, DP-81 |
| Local burnup fraction | $B$ | 3.6 at.% = 0.036 | Jung, Section 3 and Eq. (36) |
| Surface temperature | $T_s$ | 900 K | Jung, Section 3, fixed at the outer boundary |
| Radial thermal conductivity | $k(r)$ | Linearly interpolated in W/(m·K) | Jung, Fig. 5c, one curve per case |
| Constant conductivity | $k_*$ | 25 W/(m·K) | [Step 1.7 control value](../../p1_hirschhorn/step1_7_heat/inputs/heat_parameters.i), used here with Jung’s power and surface temperature |
| Radial discretization | $N$ | 1000 linear elements and a 2000-element repeat | Jung, Section 3 for the first mesh and the project plan for refinement |

### Power and temperature

[Jung, Eq. (36), PDF p. 5](../../../../doc/paper_Jung_2025#page=5) reduces linear power by 1% per at.% burnup. We interpret the printed area $\pi r^2$ as the fixed cross section $\pi R^2$. Dividing by the running radius would make heating singular at the center. The reduction is applied once. The Part 1 composition-dependent power factor is absent.

$$

q'=q'_0(1-B)=23136\,\mathrm{W/m},\qquad
\dot q=\frac{q'}{\pi R^2}=1.56393585\times10^9\,\mathrm{W/m^3}.

$$

Setting the storage term of Jung’s Eq. (25) to zero gives the stationary equation, with center symmetry and a fixed surface temperature.

$$

\frac{1}{r}\frac{\mathrm d}{\mathrm dr}\left(r k(r)\frac{\mathrm dT}{\mathrm dr}\right)+\dot q=0,
\qquad T'(0)=0,\qquad T(R)=900\,\mathrm K.

$$

In `step2_1.i`, `[Functions/prescribed_k]` reads `conductivity.csv`. `[Materials]` evaluates `k` at quadrature points and supplies uniform `qdot`. `[Kernels]` combines `ADHeatConduction` with `ADMatHeatSource`. The center has natural zero flux. Only the surface needs a `DirichletBC`. The initial 900 K everywhere is a Newton starting value. Time index 1 in `heat.csv` denotes the completed steady solve.

### Independent calculation

Integrating over the cylinder inside radius $r$ gives an outward heat flux of $\dot q\,r/2$. For normalized radius $u=r/R$, a second integration gives the temperature.

$$

-k(r)T'(r)=\frac{\dot q\,r}{2},\qquad
T(r)=T_s+\frac{q'}{2\pi}\int_u^1\frac{v}{k(Rv)}\,\mathrm dv.

$$

The analysis repeats the plan’s trapezoidal quadrature at 10001 equally spaced radii and independently uses eight-point Gauss integration split at every conductivity vertex and evaluation radius. Both use the same prescribed conductivity as PALM. A constant coefficient also gives a closed form.

$$

T(r)=T_s+\frac{q'}{4\pi k_*}(1-u^2).

$$

## 3. How the source curves were extracted

[Original panel b](reference/jung_fig5b.png) · [Original panel c](reference/jung_fig5c.png) · [Vector page](reference/jung_fig5_page.svg) · [Calibration, path transforms, clips, colors, dash patterns and hashes](reference/fig5_digitization.json)

![Visible vector vertices over the original temperature and conductivity panels](reference/fig5_digitization_overlay.png)

`pdftocairo` preserves the centerlines of the colored paths on page 7. We apply each affine transform to the local vertices and calibrate each panel with its six tick marks per axis. The first and last labeled ticks define the scale. The frame extends beyond the $u=1$ tick. The ordinate limits are 900–1000 K in Fig. 5b and 0–0.050 W/(mm·K) in Fig. 5c. The selections use stroke, panel position and span. Short legend strokes and the blue, green and orange cases are excluded. The vector paths remain available through dash gaps and overlaps.

The reference CSVs retain original and transformed coordinates, normalized radius before and after centering, radius in metres, the visibility flag and the original ordinate. The only adjustment in these tables is to set the first radius to zero within the SVG transform roundoff of $10^{-6}$ in $u$. Conversion uses $r=Ru$ and $k_{\mathrm{SI}}=1000\,k_{\mathrm{plot}}$ once. For example, the first black conductivity value is 0.01537524 W/(mm·K), or 15.37524 W/(m·K).

**Two different limits near the surface matter.**

1. **Clipping in panel c.** The red line crosses 0.050 W/(mm·K) at $u=0.982497$. The PDF retains 13 further vertices up to 0.05123722 W/(mm·K). They carry `visible=0`. The full calculation uses them. The overlay excludes them and the visible calculation ends exactly at the interpolated crossing.
2. **Final coordinate of the PDF paths.** Tick calibration places the last conductivity vertices at $u\simeq0.998982$, about 2.21 µm short of the surface. The plan describes the path as reaching the surface. For a full-domain model we assign the final conductivity vertex to $R$ in the solver table only, retaining its ordinate and all earlier vertices. This stretches just the last segment. The original table and the temperature references remain unchanged. No temperature value is extrapolated.

The modeled final 2.21 µm contributes 0.10357 K to the Baseline center rise and 0.07312 K to the red case. Shifting the final knot changes the integral **inside the original span** by +0.0000092 and +0.0000046 K, respectively. Those differences quantify the change in interpolation. The true conductivity in the unresolved interval remains unknown.

A half stroke width on the artwork corresponds to roughly 0.30 K, 0.15 W/(m·K) or 0.00235 in normalized radius. These are visual reading scales. The vector coordinates are more precise, but line simplification and interpolation between vertices remain sources of uncertainty. The extra digits below distinguish numerical effects and do not imply experimental precision.

## 4. Temperature comparisons

### Full radius

The 1000-element calculation uses a 900 K surface in both cases. Each signed difference below is PALM minus the corresponding Fig. 5b prediction. The absolute-profile comparison stops at the last panel b vertex. Coverage is 0–0.998982 in $u$ for both cases to the precision shown.

| Case | Center in Fig. 5b (K) | PALM center (K) | Center difference (K) | Radial RMS (K) | Maximum absolute difference (K) |
|---|---:|---:|---:|---:|---:|
| [Baseline](results/paper_comparison.csv) | 976.65019 | 976.65049 | +0.00030 | 0.01357 | 0.04464 |
| [Zero porosity](results/zero_porosity/paper_comparison.csv) | 943.39918 | 943.40688 | +0.00769 | 0.02430 | 0.05581 |

The maximum differences occur at $u=0.383$ and $u=0.569$, respectively. The PALM center rises are 76.65049 and 43.40688 K. The conductivity ranges are 14.7493–37.7138 and 39.9883–51.2372 W/(m·K). All conductivity values are positive. Temperature decreases from each center to the surface.

For a common radial interval $D$ the reported root-mean-square difference uses equal weight per unit radius. We integrate the squared linear difference on the union of profile knots. The cylindrical area weight belongs in power integrals.

$$

E_{\mathrm{RMS}}=\left(\frac{1}{\lvert D\rvert}\int_D
[T_{\mathrm{PALM}}(u)-T_{\mathrm{Fig.\,5b}}(u)]^2\,\mathrm du\right)^{1/2}.

$$

### Visible data alone

Let $u_b=r_b/R$ be the last common visible radius of a case’s two curves. Subtracting the temperature there cancels the contribution from the unresolved outer annulus. The original conductivity coordinates are used up to the boundary. Neither the hidden continuation beyond the crossing nor a surface temperature at $r_b$ is needed.

$$

T(r)-T(r_b)=\frac{q'}{2\pi}\int_u^{u_b}\frac{v}{k(Rv)}\,\mathrm dv.

$$

| Case | $u_b$ | Center drop from Fig. 5b (K) | Drop from Fig. 5c integral (K) | Integral minus Fig. 5b (K) | Radial RMS of drop difference (K) |
|---|---:|---:|---:|---:|---:|
| [Baseline](results/visible_comparison.csv) | 0.998982 | 76.54937 | 76.54691 | −0.00246 | 0.01294 |
| [Zero porosity](results/zero_porosity/visible_comparison.csv) | 0.982497 | 42.12873 | 42.15152 | +0.02279 | 0.03701 |

These are **temperature differences only**. In the full model the red curve’s annulus beyond the visible limit contributes another 1.25530 K. The RMS here uses a dense grid including the visible temperature and conductivity breakpoints.

![Temperature drops calculated using only the visible conductivity and temperature curves](results/visible_comparison.png)

## 5. Independent checks and mesh refinement

| Case | Center, 10001-point integral (K) | Center, split Gauss integral (K) | PALM, 1000 elements (K) | PALM, 2000 elements (K) | Maximum nodal difference from Gauss, 1000 / 2000 (K) |
|---|---:|---:|---:|---:|---:|
| Baseline | 976.650490 | 976.650490 | 976.650492 | 976.650495 | 0.000156 / 0.000038 |
| Zero porosity | 943.406819 | 943.406818 | 943.406875 | 943.406833 | 0.000057 / 0.000015 |
| Constant conductivity | 973.644175 | 973.644175 | 973.644284 | 973.644205 | 0.000109 / 0.000029 |

The analytic center for the constant case is 973.644175 K. Comparing the entire fine profile with the linearly interpolated coarse profile gives maximum absolute changes of 0.000344 K, 0.000111 K and 0.000080 K in table order. [Mesh comparison](results/refinement_comparison.csv) · [Signed radial changes](results/refinement_profile.csv)

### Source and outward heat flow

Both integrals use the axisymmetric measure. The source postprocessor integrates uniform heating over the cross section. The outward-flow postprocessor evaluates the surface gradient in the last linear element.

$$

q'_{\mathrm{source}}=2\pi\int_0^R\dot q\,r\,\mathrm dr,\qquad
q'_{\mathrm{out}}=-2\pi R\,k(R)T'(R).

$$

| Case | Integrated source on both meshes (W/m) | Outward, 1000 (W/m) | Outward minus prescribed (W/m) | Outward, 2000 (W/m) | Outward minus prescribed (W/m) |
|---|---:|---:|---:|---:|---:|
| Baseline | 23136.000 | 23125.472 | −10.528 | 23130.736 | −5.264 |
| Zero porosity | 23136.000 | 23125.167 | −10.833 | 23130.583 | −5.417 |
| Constant conductivity | 23136.000 | 23124.434 | −11.566 | 23130.216 | −5.784 |

The slope over a finite element averages the gradient across that element. The one-sided estimate at the surface has a deficit that halves on refinement, including in the analytic case. As a separate check, reassembling the heat equation at the prescribed surface node accounts for that node’s share of the heat source. The outward reaction differs from 23136 W/m by at most $6.1\times10^{-8}\,\mathrm{W/m}$. The largest absolute free-node residual is $1.09\times10^{-7}\,\mathrm{W/m}$. [Heat balance for all six solves](results/heat_balance.csv)

![Mesh changes in millikelvin and surface heat-flow discrepancies in watts per metre](results/refinement_comparison.png)

The input uses a steady Newton solve, LU/MUMPS and four Gauss points per element. A first 2000-element Baseline run with `nl_rel_tol = 1e-9` stalled at a residual near 1.01e−6, just above `nl_abs_tol = 1e-6`. All six reported runs use `nl_rel_tol = 1e-8` and the same absolute tolerance. Each took one Newton update. These tolerances control the linear heat problem’s numerical solution. The differences from the publication are reported separately.

## 6. Script reference

Run the commands below from `palm/problem/uzr/p2_jung/step2_1_heat`. The tested environments use Python 3.11 and NumPy 2.4.6. The `analysis` environment also uses Matplotlib 3.11.1. Extraction requires Poppler `pdftocairo` (tested with 22.02.0) and the local Jung PDF. Execution requires the `moose` environment and the built `../../../../palm-opt` with heat transfer and MUMPS. The scripts locate files relative to their own location. The `-B` option suppresses Python bytecode and Matplotlib uses `.cache/matplotlib/`.

### Complete workflow

The checked-in reference tables allow the first command to be skipped. The runner automatically performs preparation. Running the full sequence replaces the corresponding generated files inside this step.

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py > reference/extraction.log
conda run --no-capture-output -n moose python -B scripts/run.py > results/execution.log
conda run --no-capture-output -n analysis python -B scripts/analyze.py > results/analysis.log
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v > results/tests.log 2>&1
conda run --no-capture-output -n analysis python -B scripts/plot.py > results/plot.log
```

The 1000-element Baseline writes directly to `results/`. The other cases use `results/zero_porosity/` and `results/constant/`. The 2000-element cases repeat this layout below `results/refinement/`. Each folder contains the same solver input and output names. `paper_comparison.csv` applies only to the two cases with a published temperature profile. Their mesh-independent `visible_comparison.csv` files are kept once, in the 1000-element folders.

| File | Purpose, inputs and outputs | Invocation or API |
|---|---|---|
| `scripts/digitize.py` | Reads page 7 of `doc/paper_Jung_2025`. Saves the SVG, panel PNGs, four vertex CSVs and `fig5_digitization.json` in `reference/`. Independent of every calculation. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py` |
| `scripts/heat.py` | Shared constants, paths, table integrity checks and conductivity preparation. Reads Fig. 5c, writes `conductivity.csv` and `case.json` for each run. The other scripts and tests import its utilities. `run.py` calls `prepare(case, nx)`. | `conda run --no-capture-output -n moose python -B scripts/heat.py` prepares all six cases without solving. With `PYTHONPATH=scripts` use `from heat import conductivity` and `conductivity("baseline")` to read the model arrays without writing. |
| `scripts/run.py` | Prepares all cases, runs `step2_1.i` and checks for fresh, completed output. Writes `heat.log`, `heat.csv`, `heat_profile_0001.csv`, `heat.e`, `command.json` and `execution.json` with input and CSV hashes. | `conda run --no-capture-output -n moose python -B scripts/run.py` |
| `scripts/diagnostics.py` | Library for `analyze.py` and `tests/test_model.py`. `completed` checks hashes and reads a saved solve. `heat_drop`, `uniform_grid`, `visible_curves`, `radial_rms` and `heat_balance` operate on arrays. No files written. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from diagnostics import completed, heat_balance; print(heat_balance(*completed('baseline', 1000)))"` |
| `scripts/analyze.py` | Reads the six completed cases and reference CSVs. Writes `final_profile.csv`, `integral_profile.csv`, comparison tables and `summary.json` per relevant case. Writes `heat_balance.csv`, `refinement_comparison.csv`, `refinement_profile.csv` and `verification.json` in `results/`. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py` |
| `scripts/plot.py` | Reads stored reference and analysis data. Writes `reference/fig5_digitization_overlay.png` and PNG/PDF pairs for `comparison`, `visible_comparison` and `refinement_comparison` in `results/`. | `conda run --no-capture-output -n analysis python -B scripts/plot.py --reference-only` draws just the overlay. Omit the flag for all plots. |
| `tests/test_model.py` | Eight tests of heat integrals, radial weighting, invalid profiles, source calibration, clipping, saved heat balances and constant-case refinement. Reads the reference and completed solves. No case files changed. | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v` |

The optional workflow flag is `--reference-only`. To regenerate **all figures from saved data**, use this single command.

```bash
conda run --no-capture-output -n analysis python -B scripts/plot.py
```
