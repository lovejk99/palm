# Step 1.4 — Zirconium diffusion across a moving beta–gamma interface

After 16.5 h at 750 °C, how far has the interface moved, and how is zirconium distributed on either side? Step 1.4 models a diffusion couple with beta uranium on the left and a gamma U–Zr alloy on the right. Two runs start from the same specimen. Changing only the gamma chemical mobility moves the calculated final interface from **261.04 µm** (fitted mobility) to **295.72 µm** (Li mobility). The initial interface was at **339 µm**.

Edit `step1_4.i` to change the model. Open `step1_4_annotated.i` for a block-by-block explanation. To reproduce the run or redraw an existing figure, use the commands in the final section. [Simulation input](step1_4.i) · [Annotated copy](step1_4_annotated.i) · [Run and plot commands](#scripts-purpose-and-usage)

## Model and source data

Hirschhorn et al., *Reexamination of a U-Zr diffusion couple experiment using quantitative phase-field modeling and sensitivity analysis* (2020), supplies the experiment and both comparison cases. Table 1 compares four quantities for the fitted case. The top panel of Fig. 7 shows how replacing the gamma mobility changes the final composition profile. The fitted mobilities were calibrated against this experiment. [Hirschhorn et al., Table 1](../../../../doc/paper_Hirschhorn_2020#page=6) · [Fig. 7](../../../../doc/paper_Hirschhorn_2020#page=9)

| Model input | Value used in Step 1.4 |
| --- | --- |
| Specimen and mesh | One-dimensional, −161 to 839 µm, with 1000 linear elements spaced 1 µm apart |
| Anneal and boundaries | Uniform 1023.15 K for 59400 s. Both ends have zero solute flux and zero normal phase gradient. |
| Initial Zr content | Nominally pure U on the left and 18.6 at.% Zr on the right |
| Interface parameters | Width 10 µm, energy 1 J/m², shape constant 2.94, phase mobility 10⁻⁹ m³/(J s) |
| Phase free energies | Step 1.1’s `original_beta` and `original_gamma` (Quaini), evaluated at the annealing temperature, with Hirschhorn’s beta interaction energy of 21500 J/mol and molar volume of 1.309 × 10⁻⁵ m³/mol |

The free energies determine how Zr partitions between beta and gamma. Each molar energy is divided by the molar volume to obtain an energy density. At 1023.15 K the gamma-U expression uses its branch below 1049 K. A common-tangent calculation gives equilibrium Zr fractions of 0.020095 in beta and 0.039596 in gamma, compared with the paper’s approximate 0.02 and 0.04. Using Quaini’s original 27000 J/mol beta interaction instead gives 0.006553 and 0.022510. Both production runs use 21500 J/mol. [Quaini et al., thermodynamic assessment](../../../../doc/paper_Quaini_2018) · [Hirschhorn et al., Fig. 2 and accompanying text](../../../../doc/paper_Hirschhorn_2020#page=5) · [Calculated tie-lines](results/thermodynamic_check.json)

## How the five fields are initialized

**Two fields follow the paper’s Eq. 14 directly.** The phase field $\phi$ runs from 0 (beta) to 1 (gamma). The total Zr atom fraction $c$ runs from the left composition $c_L$ to the right composition $c_R$. Both use the same smooth transition centered at $x_0=339\,\mathrm{\mu m}$.

$$

\phi(x,0)=\frac{1}{2}\left[1+\tanh\left(\frac{x-x_0}{\sqrt{2\kappa/W}}\right)\right],
\qquad c(x,0)=c_L+(c_R-c_L)\phi(x,0).

$$

Here $\kappa$ is the gradient-energy coefficient and $W$ the barrier height. With interface width $\ell$, interface energy $\sigma$ and shape constant $\alpha$, Eqs. 11–12 give $\kappa=3\ell\sigma/\alpha$ and $W=6\alpha\sigma/\ell$. The length inside the tanh therefore reduces to $\ell/\alpha=10/2.94\,\mathrm{\mu m}$. In `[Functions]`, `[initial_phi]` evaluates that profile and `[initial_c]` converts it to composition. The `[ICs]` blocks assign the results. The input uses $c_L=10^{-8}$ to keep the ideal-mixing logarithms finite on the pure-U side and $c_R=0.186$. [Hirschhorn et al., Eqs. 11–14](../../../../doc/paper_Hirschhorn_2020#page=4)

**The other three fields require a local thermodynamic calculation.** Given $c$ and $\phi$, the Kim–Kim–Suzuki (KKS) model determines the Zr fraction *within* each phase, $c_\beta$ and $c_\gamma$, and their common diffusion potential $w$. The preparation script solves the composition balance and equal-slope equations below at each mesh node. It saves `x,c,phi,c_beta,c_gamma,w` in `results/initial_conditions.csv`. Only the final three columns are read back by the input. [Preparation code](scripts/thermodynamics.py) · [Initial values](results/initial_conditions.csv)

For example, at 339 µm the analytic profile gives $\phi=0.5$ and $c=0.093000005$. The partition calculation gives $c_\beta=0.039133$ and $c_\gamma=0.146867$. The phases carry equal weight at this point, so their average recovers the total composition. During annealing, the coupled transport and interface equations determine how these fields change.

## How to read the kernels

Each kernel adds a term to an equation. The `variable` entry identifies the **equation row** receiving that term. Read `[w_res]` and `[time]` together. Both use `variable = w`, while `v = c` in `[time]` tells MOOSE to differentiate the conserved composition with respect to time. This is the split Cahn–Hilliard layout used in PALM’s diffusion example. [PALM split input](../../../soret_diffusion/split/split.i) · [MOOSE two-phase KKS example](../../../../../moose/modules/phase_field/test/tests/KKS_system/kks_example_split.i)

| Equation row | Kernel blocks | What the equation determines |
| --- | --- | --- |
| `c` | `[c_res]` | $w=\partial f_\beta/\partial c_\beta$ |
| `w` | `[w_res]`, `[time]` | $\partial_t c=-\partial_x j,\quad j=-M_c\,\partial_x w$ |
| `c_gamma` | `[phase_partition]` | $c=(1-h)c_\beta+h c_\gamma$ |
| `c_beta` | `[equal_potentials]` | $\partial f_\beta/\partial c_\beta=\partial f_\gamma/\partial c_\gamma$ |
| `phi` | `[phase_time]`, `[phase_bulk_energy]`, `[phase_bulk_potential]`, `[phase_interface]` | The four terms give the phase time derivative, the energy difference and barrier, the effect of solute partitioning, and the cost of a steep interface. |

Here $h$ is the local gamma weight, ranging from 0 in beta to 1 in gamma. The quantity $j$ is the composition flux in m/s, written as $\tilde J/\rho$ in the paper. Its driving force is the spatial gradient of $w$. Since the free energies are per unit volume, the field `w` has units of J/m³. The similarly named parameter `w = ${barrier_value}` inside `[phase_bulk_energy]` supplies the constant $W$ in the interface energy.

## How the materials supply those equations

A material calculates a named property at the current local field values. For example, `[beta_energy]` reads `c_beta` and publishes `property_name = f_beta`. The kernel `[c_res]` requests it with `fa_name = f_beta` and takes its composition derivative. The other connections follow the same pattern.

| Material block | Property it supplies | Where it goes |
| --- | --- | --- |
| `[beta_energy]`, `[gamma_energy]` | `f_beta`, `f_gamma` and their derivatives | `[c_res]` uses the beta slope, `[equal_potentials]` compares both slopes, `[phase_bulk_energy]` uses both energies, and `[phase_bulk_potential]` uses the beta slope. |
| `[switch]` | Gamma weight `h` from `phi` | `[phase_partition]` uses the weight. Both phase bulk terms use its derivative. |
| `[barrier]` | Double-well shape `g` from `phi` | `[phase_bulk_energy]` uses its derivative to favor bulk beta and gamma. |
| `[interface_constants]` | Phase mobility `L` and gradient coefficient `kappa_phi` | Both bulk terms and `[phase_interface]` use `L`. The interface term also uses `kappa_phi`. |
| `[chemical_mobility]` | Mixed chemical mobility `M_c` | `[w_res]` uses it to convert the potential gradient into Zr flux. |

**What changes between the two runs?** In both, `[chemical_mobility]` evaluates $M_c=(1-h)M_\beta+hM_\gamma$. It computes its weight locally using the same polynomial as `[switch]` over $0\leq\phi\leq1$. The beta mobility always uses Hirschhorn’s Eq. 15. The switch `use_li_gamma` selects the gamma contribution. [Hirschhorn et al., Eqs. 15–16](../../../../doc/paper_Hirschhorn_2020#page=5)

- **Fitted case** (`use_li_gamma = 0`, output prefix `beta_gamma`). The block evaluates the published gamma fit, Eq. 16, at `c_gamma`.
- **Li case** (`use_li_gamma = 1`, output prefix `dictra_gamma`). The block takes `M_li_gamma` from the five materials below. Li’s Table 2 provides the U and Zr mobility parameters for the gamma alloy. Hirschhorn’s Eq. 25 converts the two atomic mobilities into one chemical mobility. [Li et al., *Computational study of atomic mobility for the bcc phase of the U–Pu–Zr ternary system*](../../../../doc/paper_Li_2010) · [Hirschhorn et al., Eq. 25](../../../../doc/paper_Hirschhorn_2020)

```text
[Q_U_gamma]  → [beta_U_gamma]  ─┐
                                ├→ [M_li_gamma] → [chemical_mobility] → [w_res]
[Q_Zr_gamma] → [beta_Zr_gamma] ─┘
```

Read each branch from left to right. The first block evaluates the species parameter $Q_i$ from gamma composition and temperature. The second evaluates the atomic mobility $\beta_i=\exp(Q_i/(RT))/(RT)$, where $R$ is the gas constant. Both branches describe atoms **in gamma**. They meet in $M_\gamma^{\mathrm{Li}}=V_m c_\gamma(1-c_\gamma)[c_\gamma\beta_{\mathrm U}+(1-c_\gamma)\beta_{\mathrm{Zr}}]$, where $V_m$ is the molar volume.

## Results after 16.5 h

### Fitted case against Table 1

The interface position is where $\phi=0.5$. The analysis uses the final composition profile and the Boltzmann–Matano construction in Eqs. 17–21 to recover the flux and effective diffusivities. The Matano plane, the mass-balance origin for that calculation, is at 339.00 µm. The beta and gamma diffusivity integrals stop at $\phi=0.01$ and $\phi=0.99$ to exclude the diffuse interface. The experimental and published simulation values come directly from Table 1. [Transcribed table](reference/table1.csv) · [Calculated differences](results/paper_comparison.csv) · [Composition, flux and diffusivity plots](results/baseline_comparison.png)

| Quantity | Experiment | Published simulation | PALM | PALM − experiment |
| --- | ---: | ---: | ---: | ---: |
| Interface position (µm) | 263 | 260 | 261.04 | −1.96 |
| Peak flux magnitude (10⁻⁶ µm/s) | 40 | 41 | 40.22 | +0.22 |
| Effective beta diffusivity (10⁻¹⁵ m²/s) | 60 | 67 | 66.79 | +6.79 |
| Effective gamma diffusivity (10⁻¹⁵ m²/s) | 30 | 33 | 32.05 | +2.05 |

### Both mobility cases against Fig. 7

The solid lines below are the paper’s calculated profiles, digitized from the top panel of Fig. 7 on PDF page 9. The dashed lines are PALM profiles. The extraction maps axis ticks to physical coordinates and traces the red and blue curves separately. The estimated reading uncertainty is 2 µm horizontally and 0.001 in Zr atom fraction vertically. [Extraction method](reference/methods.txt) · [Source-image overlay](reference/digitization_overlay.png)

![Final Zr atom fraction versus position for the fitted and Li gamma mobilities, comparing the two published curves with PALM](results/dictra_comparison.png)

Three crossings quantify the horizontal displacement of the Li curve. Differences are calculated before rounding. A positive value places the PALM crossing farther to the right. [Digitized crossings](reference/fig7_dictra_targets.csv) · [Calculated crossings](results/dictra_comparison.csv)

| Zr atom fraction | Paper position (µm) | PALM position (µm) | PALM − paper (µm) |
| ---: | ---: | ---: | ---: |
| 0.08 | 339.56 | 340.35 | +0.80 |
| 0.12 | 370.81 | 371.15 | +0.34 |
| 0.16 | 388.68 | 389.35 | +0.67 |

### Numerical checks

In both saved runs the maximum relative change in integrated Zr was $2.78\times10^{-15}$. The largest excursion of $\phi$ above 1 was $7.19\times10^{-7}$. The normalized, assembled KKS residuals were at most $6.5\times10^{-15}$. Evaluating the constraints separately at individual nodes gave larger maxima for the fitted case, $1.52\times10^{-4}$ in atom fraction and 0.739 J/mol in potential. The solver enforces the equations in their integrated finite-element form. [Full diagnostics](results/summary.json)

In the earlier input-layout check, both mobility cases were rerun and compared with the saved profiles. It reached 59400 s in 66 steps for the fitted case and 49 for the Li case. Across all 1001 nodes, the largest changes in final Zr atom fraction were $1.20\times10^{-14}$ and $1.06\times10^{-14}$, respectively.

## Script reference and usage

Run the commands from this step directory. Use `moose` for execution and
thermodynamic preparation. Preparation uses `pyhit` from the sibling MOOSE
checkout to read `step1_4.i`. Set `MOOSE_DIR` if the checkout lives elsewhere.
Use `analysis` with NumPy, Pillow and Matplotlib for extraction, analysis
and plotting. The analysis reads the thermodynamic constants saved by preparation.

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py
conda run --no-capture-output -n analysis python -B scripts/analyze.py
conda run --no-capture-output -n analysis python -B scripts/plot.py
```

With stored reference curves, skip extraction. Run just the plotting command
to regenerate figures from saved tables, or add `--reference-only` for the
source digitization overlay. If only raw runs and the preparation report
are available, run analysis first.

| Script | Inputs, purpose, and outputs | Command or API |
| --- | --- | --- |
| `scripts/digitize.py` | Extracts Fig. 7 from the saved page-9 SVG, using `pdftocairo` on the local PDF if needed. Writes the source JPEG, coordinate CSVs, rejected pixels and crossing positions in `reference/`. Table 1 is transcribed separately. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py` |
| `scripts/thermodynamics.py` | Reads mesh and constants from `step1_4.i`, solves the starting partition and both common tangents, and writes `results/initial_conditions.csv` and `results/thermodynamic_check.json`. The runner calls `prepare(nx=None)`. Analysis calls `energy(phase, c, temperature=..., vm=..., interaction=...)` and `switch(phi)`. | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py` |
| `scripts/run.py` | Prepares the initial fields and runs both mobilities in `step1_4.i`. Writes per-case logs, scalar histories, final profiles and Exodus files. | `conda run --no-capture-output -n moose python -B scripts/run.py` |
| `scripts/analyze.py` | Reads completed histories, profiles, the saved thermodynamic check and reference coordinates. Writes two analyzed profiles, two comparison CSVs and `summary.json`. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py` |
| `scripts/plot.py` | Plots saved tables and summary alongside stored source curves. Writes the two comparison figures as PNG and PDF in `results/`, and the digitization overlay in `reference/`. | `conda run --no-capture-output -n analysis python -B scripts/plot.py`. Add `--reference-only` to draw only the overlay. |
