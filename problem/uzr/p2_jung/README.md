# Part 2 — Heat flow and redistribution in DP-81 and DP-11

**The model predicts more Zr at the center of DP-11 than DP-81. Both depleted regions begin farther inward than in Jung’s figures.** The calculated center Zr fractions are 0.65373 and 0.50346, respectively. Matched controls show that 5% sodium lowers the calculated center temperature by 4.61 K for DP-11 and 4.12 K for DP-81.

The main unresolved question is how the authors obtained the thermal fields. For DP-81 the published conductivity explains the published temperature, but the printed material equations give lower conductivities. For DP-11 the phase crossing in Fig. 4 would require greater conductivity than the equations allow under the assumed steady heat balance. The evidence for each pin is different.

[Project plan](../../../doc/Plan_v1.md#4-part-2-porosity-and-sodium-infiltration) · [Two-pin table](step2_5_dp11/results/two_pin_response.csv) · [Radial profiles](step2_5_dp11/results/two_pin_profiles.csv) · [Changes, markers and input hashes](step2_5_dp11/results/two_pin_comparison.json) · [Script reference](#6-script-reference)

![PALM Baseline predictions for DP-81 and DP-11 at their respective final burnups](step2_5_dp11/results/two_pin_comparison.png)

## 1. What each step establishes

The source is [Jung, Kim and Chang (2025), *Investigating constituent redistribution in U-Zr metallic fuels: A phase-field approach incorporating porosity and sodium infiltration*](../../../doc/paper_Jung_2025), Annals of Nuclear Energy 224, 111679. The sequence first checks the heat equation, then examines the inputs that determine conductivity, then couples that result to composition and phase evolution.

| Step | What is varied or prescribed | Main observation |
|---|---|---|
| [2.1 — Prescribed conductivity](step2_1_heat/ReadMe.md) | Use the black and red Fig. 5c paths as inputs to a heat-only calculation. | Center temperatures are 976.65 and 943.41 K, compared with 976.65 and 943.40 K in Fig. 5b. [Figure](step2_1_heat/results/comparison.png) |
| [2.2 — Dense fuel](step2_2_k0/ReadMe.md) | Evaluate the dense law at Jung’s states and then couple it to redistribution. | At the published center state the equation gives 29.74 W/(m·K), compared with 39.99 in the red Fig. 5c profile. The coupled center is 957.52 K. [Diagnostic](step2_2_k0/results/review/diagnosis.png) |
| [2.3 — Dry porosity](step2_3_porosity/ReadMe.md) | Compare dense, 10%, 20%, 30% and phase-dependent porosity at zero sodium. | Changing fixed porosity from 0 to 30% raises center temperature by 40.79 K. The dry phase-dependent control supplies the reference for sodium. [Figure](step2_3_porosity/results/comparison.png) |
| [2.4 — DP-81 Baseline](step2_4_sodium/ReadMe.md) | Compare 5%, 25% and 50% sodium. Test 5% with the three fixed nonzero porosities. | At 50% the calculated center is 24.49 K cooler than at 5%. The difference between Fig. 6b curves is 20.82 K. [Figure](step2_4_sodium/results/comparison.png) |
| [2.5 — DP-11 transfer](step2_5_dp11/ReadMe.md) | Change pin conditions and assumed time while retaining the same material model. | The calculated Zr minimum occurs at 44.3% of the radius. The visible low region in Fig. 4 spans parts of 64.6–69.5%. [Figure](step2_5_dp11/results/comparison.png) |

Step 2.1 uses all retained vector vertices for the full heat solve, including the red tail clipped by the panel. It places the final conductivity knot at the surface for that solve. [The visible-interval check](step2_1_heat/ReadMe.md) documents both choices. Subsequent source comparisons retain the calibrated endpoints and exclude unresolved intervals.

## 2. Baselines and matched controls

Both Baselines start with uniform Zr atom fraction 0.23 and gamma fraction $\phi=0.5-0.1u$ at normalized radius $u=r/R$. We solve fresh heat equilibrium, then initialize the KKS phase compositions. The radius is 2.17 mm. Phase-dependent porosity grows to the local saturation law at 1 at.% burnup. The 5% sodium ramp then ends at 1.5 at.%. The simulations use the same free energies, kinetic factors, interface parameters and heat materials. No parameters were refitted for DP-11.

| Pin | Surface K | Initial W/m | Final burnup in at.% | Final W/m | Assumed days | Time in s |
|---|---:|---:|---:|---:|---:|---:|
| DP-81 | 900 | 24000 | 3.6 | 23136 | 284 | 24537600 |
| DP-11 | 910 | 25000 | 7.7 | 23075 | 583.146667 | 50383872 |

[Jung, pp. 5–6](../../../doc/paper_Jung_2025#page=5) supplies the operating inputs and linear burnup prescription. The absolute times come from [the project assumptions](../../../doc/Plan_v1.md#42-jung-source-interpretations). The 284 days refer to experimental DP-81 irradiation to peak burnup. DP-11 uses the corresponding burnup and power scaling. Its initial composition, phase profile and 90 K temperature guess are transferred assumptions.

The following values are calculated at the center. Conductivity is in W/(m·K). Every row starts from fresh fuel.

| Case | DP-81 Zr | DP-11 Zr | DP-81 K | DP-11 K | DP-81 conductivity | DP-11 conductivity |
|---|---:|---:|---:|---:|---:|---:|
| Baseline | 0.50346 | 0.65373 | 989.24 | 1002.28 | 12.04 | 9.75 |
| Dry | 0.51227 | 0.67316 | 993.36 | 1006.90 | 11.25 | 8.82 |
| Half duration | 0.42632 | 0.53938 | 988.92 | 1001.22 | 13.28 | 11.61 |
| Initial Zr 0.225 | 0.50143 | 0.65117 | 988.42 | 1001.40 | 12.06 | 9.78 |

To isolate one change, subtract each pin’s own Baseline from the corresponding control. The dry control removes sodium, the half-duration case rescales the entire burnup schedule, and the inventory case changes only the initial Zr fraction.

| Pin | Dry Zr change | Dry K change | Half-time Zr change | Half-time K change | Inventory Zr change | Inventory K change |
|---|---:|---:|---:|---:|---:|---:|
| DP-81 | +0.00881 | +4.12 | −0.07713 | −0.32 | −0.00203 | −0.82 |
| DP-11 | +0.01943 | +4.61 | −0.11435 | −1.07 | −0.00256 | −0.89 |

Duration has a large effect on how much Zr reaches the center even though it changes final temperature by about 1 K or less. The initial-inventory change has a smaller center effect. Neither adjustment resolves the radial discrepancies. See the [DP-81 sensitivities](step2_4_sodium/results/sensitivity_comparison.png) and [DP-11 sensitivities](step2_5_dp11/results/sensitivity_comparison.png).

## 3. Comparison with the paper

### Source profiles and experimental data

Use the first outward descending gamma crossing at 0.75 and alpha/beta equality with a nonzero combined fraction. Values below are normalized radii. The authors’ printed zone boundaries are separate annotations.

| Profile | Gamma crossing | Alpha/beta equality | Printed zone lines |
|---|---:|---:|---|
| DP-81 PALM | 0.3572 | 0.7611 | — |
| [DP-81 Fig. 3b](step2_4_sodium/results/fig3b_comparison.png) | 0.3723 | 0.6272–0.6304 | 0.3854 and 0.6671 |
| [DP-81 black Fig. 6](step2_4_sodium/results/baseline_comparison.png) | 0.3906 | 0.6970 inferred from temperature | — |
| DP-11 PALM | 0.4290 | 0.8253 | — |
| [DP-11 Fig. 4](step2_5_dp11/results/comparison.png) | 0.5070 | 0.6896–0.6937 | 0.5205 and 0.7224 |

The two raster figures show an outward shift in both markers from DP-81 to DP-11. The calculated markers also move outward. Both PALM gamma edges lie inward of the observed ones and both alpha/beta equalities lie farther outward.

Jung describes Fig. 3b as the Baseline. Its visible Zr and gamma strokes follow the orange 30% porosity profiles in Fig. 5 more closely than the black Baseline. The [source-only comparison](step2_4_sodium/results/source_consistency.png) preserves the labels. The black Fig. 5 and Fig. 6 vector paths coincide and count once.

| Zr comparison | Shared radial coverage | Radial RMS | PIE symbols | Point RMS |
|---|---:|---:|---:|---:|
| [DP-81 Fig. 6a](step2_4_sodium/results/fig6a_comparison.csv) | 99.90% | 0.1418 | [138](step2_4_sodium/results/pie_comparison.csv) | 0.1088 |
| [DP-81 Fig. 3b](step2_4_sodium/results/fig3b_c_comparison.csv) | 43.41% | 0.1483 | Same series | — |
| [DP-11 Fig. 4](step2_5_dp11/results/fig4_c_comparison.csv) | 48.98% | 0.2382 | [77 resolved](step2_5_dp11/results/pie_comparison.csv) | 0.1484 |

All Zr differences are atom fractions. Radial root-mean-square differences use the visible intervals. Post-irradiation examination (PIE) residuals use one observation per resolved square. Jung cites Chang et al. (1994), Figs. II.2 and II.3. Occlusion and coverage differ across panels. The numbers cannot rank the two pin models on an identical domain.

### What remains unexplained

- **DP-81.** With the paper’s own Zr, temperature and gamma profiles, the printed conductivity law gives center values of 12.43, 16.59 and 23.21 W/(m·K) at 5%, 25% and 50% sodium. Fig. 6c gives 15.38, 21.08 and 27.33. Integrating the plotted conductivity reconstructs Fig. 6b with radial RMS differences below 0.03 K. [Thermal checks](step2_4_sodium/results/fixed_state_comparison.png)
- **DP-11.** Fig. 4 provides no thermal profiles. Even allowing two extra pixels beyond the observed alpha/beta crossing, the steady heat balance needs an outer-annulus harmonic mean of 37.60 W/(m·K). The printed correlations at 5% sodium permit at most 33.28 under the adopted conditions. [Derivation and assumptions](step2_5_dp11/ReadMe.md#4-why-the-phase-crossing-is-difficult-to-reproduce)
- **Remaining uncertainty.** The temperature dependence of the material implementation, the authors’ exact sodium histories, duration, mobility parameters and correspondence between plotted cases and inputs remain uncertain. We cannot identify a single cause from the published curves.

## 4. What changed from Part 1

[Hirschhorn et al. (2019), *A study of constituent redistribution in U–Zr fuels using quantitative phase-field modeling and sensitivity analysis*](../../../doc/paper_Hirschhorn_2019) supplied the Part 1 radial targets. We re-read the saved [Step 1.8](../p1_hirschhorn/step1_8_dp81/ReadMe.md) and [Step 1.9](../p1_hirschhorn/step1_9_dp11/ReadMe.md) calculations using the same marker definitions. Each row is a PALM result. Positions are normalized radii and the temperature rise is center minus surface.

| Pin | Model | Center Zr | Center K | Rise in K | Gamma edge | Alpha/beta | Trough position | Minimum Zr |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| DP-81 | Part 1 | 0.44719 | 974.86 | 74.71 | 0.3856 | 0.7520 | 0.545 | 0.01376 |
| DP-81 | Part 2 | 0.50346 | 989.24 | 89.24 | 0.3572 | 0.7611 | 0.370 | 0.01504 |
| DP-11 | Part 1 | 0.52934 | 980.62 | 70.47 | 0.4564 | 0.8205 | 0.545 | 0.01224 |
| DP-11 | Part 2 | 0.65373 | 1002.28 | 92.28 | 0.4290 | 0.8253 | 0.443 | 0.01272 |

![Part 1 and Part 2 calculated Zr and temperature rise for each pin](step2_5_dp11/results/part1_context.png)

| Input | Part 1, Steps 1.8–1.9 | Part 2, Steps 2.4–2.5 |
|---|---|---|
| Initial Zr fraction | 0.22 | 0.23 |
| Initialization | Fresh thermal equilibrium and local equilibrium phase fractions | Prescribed gamma field, fresh heat solve and KKS partition |
| DP-81 and DP-11 surface K | 900.15 and 910.15 | 900 and 910 |
| Volumetric source | [Galloway composition factor](../p1_hirschhorn/step1_9_dp11/ReadMe.md) multiplying the burnup-reduced source | Spatially uniform source reduced by burnup |
| Conductivity | [Kim alloy correlation and empirical burnup factor](../p1_hirschhorn/step1_7_heat/ReadMe.md) | [Jung’s dense correlation, phase porosity and sodium correction](step2_4_sodium/ReadMe.md#2-from-burnup-to-conductivity-and-temperature) |

The Part 1 source multiplier is $1.248345-1.128840c$. The same nominal powers, durations and optimized mobility convention are retained. Several thermal and initial conditions change together, so the difference between parts cannot be attributed to sodium alone. Part 1 and Jung also credit different experimental sources. Each study retains its own digitization.

## 5. Numerical resolution

The common Baseline uses 1000 elements, a 10 s first step and a 100000 s cap. The paired calculation uses 2000 elements, 5 s and 50000 s. The pointwise maxima are concentrated near moving composition gradients.

| Pin | Steps main / refined | Center Zr change | Zr RMS | Maximum Zr change | Maximum temperature change in K |
|---|---:|---:|---:|---:|---:|
| [DP-81](step2_4_sodium/results/refinement_comparison.json) | 321 / 551 | −0.00000920 | 0.000306 | 0.01198 | 0.000617 |
| [DP-11](step2_5_dp11/results/refinement_comparison.json) | 591 / 1060 | −0.00000381 | 0.000211 | 0.01128 | 0.000880 |

Both studies independently varied mesh and time cap. The 500-element DP-81 run reached a transient gamma fraction of 1.002426. The maximum resulting conductivity change relative to the bounded field was 0.01219 W/(m·K). No DP-11 run exhibited phase overshoot. The detailed [DP-81 diagnostics](step2_4_sodium/ReadMe.md#8-numerical-checks) and [DP-11 diagnostics](step2_5_dp11/ReadMe.md#6-numerical-checks) retain area-weighted inventory, source power, weak KKS residuals, saved field extrema and completed times.

## 6. Script reference

The Part 2 root contains no executable helpers. Run commands **from the owning step directory**. Each linked reference lists all programs, library APIs, tests, flags, file dependencies and outputs for that step. Use the `moose` conda environment and the built `palm-opt` for execution. The `analysis` environment supplies NumPy, Pillow and Matplotlib. Extraction uses the local PDF and Poppler. Workflow order is source extraction, preparation and simulation, independent checks where applicable, analysis, plotting and tests.

| Step and complete program reference | Workflow and dependencies |
|---|---|
| [2.1 script reference](step2_1_heat/ReadMe.md#6-script-reference) | `scripts/digitize.py` extracts Fig. 5. `scripts/run.py` prepares conductivity and solves heat flow. `scripts/analyze.py` and `scripts/plot.py` produce the checks and curves. |
| [2.2 script reference](step2_2_k0/ReadMe.md#7-script-reference) | Extract, run fresh checks, execute `scripts/checks.py`, then run and analyze the coupled cases. `scripts/run.py --case review` and `scripts/analyze.py --review` regenerate the extra diagnostics. |
| [2.3 script reference](step2_3_porosity/ReadMe.md#8-script-reference) | Extract, run both meshes, check the fixed states, analyze and plot. These dry profiles are inputs to Step 2.4. |
| [2.4 script reference](step2_4_sodium/ReadMe.md#9-script-reference) | Extract, run the series, check, analyze and plot. Reads the Step 2.3 dry controls. |
| [2.5 script reference](step2_5_dp11/ReadMe.md#7-script-reference) | Extract, run, check and analyze. `scripts/two_pin.py` reads Steps 1.8, 1.9, 2.4 and 2.5, then writes the common tables in `step2_5_dp11/results/`. Plot and test last. |

To regenerate this report’s two-pin figures from existing profiles, run the following commands in `step2_5_dp11/`. If the common tables are current, only the second command is needed. The plot command also redraws that step’s own figures.

```bash
conda run --no-capture-output -n analysis python -B scripts/two_pin.py
conda run --no-capture-output -n analysis python -B scripts/plot.py
conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v
```
