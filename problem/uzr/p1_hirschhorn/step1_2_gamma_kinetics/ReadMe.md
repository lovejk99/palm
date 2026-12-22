# Step 1.2 — Gamma diffusion data: sources, formulas, and use

**Yes: the purpose of this step is to supply diffusion data for the gamma phase.**
For the Hirschhorn model, the required data are two composition- and
temperature-dependent tracer diffusivities, one for U and one for Zr. Li's
published assessment supplies both. We evaluate that assessment and convert it
to the chemical mobility required by the phase-field solver.

The previous explanation made this harder to follow by presenting diffusion,
MOOSE's mobility convention, and later thermal transport together. The useful
sequence is:

1. Obtain the published gamma diffusion parameters from Li.
2. Calculate the two tracer diffusivities and convert them to chemical mobility.
3. Combine that mobility with step1_1 thermodynamics in the step1_3 diffusion couple.

There is no diffusion simulation or new parameter fitting here. The main
numerical output is [results/diffusion_coefficients.csv](results/diffusion_coefficients.csv).
Thermal transport is retained for compatibility, but explained separately near
the end because step1_3 does not use it.

## 1. What does “a gamma diffusion coefficient” mean here?

Throughout this step, $c=c_\gamma=x_{\mathrm{Zr}}$ is the **Zr atom fraction**,
$x_U=1-c$, and $T$ is in kelvin. For example, $c=0.22$ means 22 at.% Zr, not
22 wt.% Zr. Gamma denotes the bcc U–Zr solution; the bcc Zr end member is commonly
called beta-Zr. The mobility symbol $\beta_i$ does not mean the beta phase.

| Quantity | Meaning | Unit | Role |
| --- | --- | --- | --- |
| $D_U^*(c,T)$, $D_{\mathrm{Zr}}^*(c,T)$ | Tracer diffusivities: motion of each species in an alloy of specified composition | $\mathrm{m^2/s}$ | Primary diffusion data from Li |
| $\beta_i=D_i^*/(RT)$ | Atomic mobility of species $i$; called $M_i$ by Li | $\mathrm{m^2\,mol/(J\,s)}$ | Same kinetic information in another normalization |
| $M_c^\gamma$ | Chemical mobility multiplying the gradient of the phase-field chemical potential | $\mathrm{m^5/(J\,s)}$ | Input consumed by PALM |
| $\widetilde D_\gamma$ | Alloy interdiffusion coefficient relating composition flux to composition gradient under isothermal conditions | $\mathrm{m^2/s}$ | Requires kinetics **and** the chosen free energy |

A Fick-law calculation could use a single measured or assessed
$\widetilde D_\gamma(c,T)$ directly. A constant coefficient can also be a deliberate
approximation over a narrow range. Here the aim is to follow Hirschhorn's
composition-dependent model and reuse step1_1 thermodynamics, so we retain Li's
two species functions. Choosing one arbitrary constant would change that model.

## 2. Why these sources, and what was actually taken from them?

| Source and exact location | Why it is needed | Data taken here |
| --- | --- | --- |
| Hirschhorn et al. (2019), §2.1, Eq. (15), journal p. 146; reference [37] | This is the model being reproduced. It explicitly identifies Li's DICTRA assessment as the source of gamma atomic mobilities. | The formula converting the two atomic mobilities into chemical mobility; reference molar volume from p. 145 |
| Li et al. (2010), Eqs. (1)–(3), p. 221; Table 2, p. 222 | Hirschhorn names the source but does not reproduce its coefficient table. Li supplies the actual numerical kinetic model. | Four pure-host expressions and eight U–Zr interaction expressions, transcribed in §3 below |
| Li et al. (2010), Fig. 2a,c, p. 222 | A small check that our transcription reproduces the published curves | Two readings at 1100 K; these do not determine or fit the parameters |
| Step1_1 / Quaini thermodynamics | Needed later to turn kinetics into alloy interdiffusion | No additional thermodynamic data are imported by this step; §4 explains the interface |
| Hirschhorn (2019), Eq. (17), p. 146 and reference [34]; Mohanty et al. (2011), Eq. (3) and text, p. 212 | Hirschhorn separately cites Mohanty's average heats of transport for the temperature-gradient term | Only the thermal preview in §7; neither source supplies extra diffusion coefficients here |

The local original papers are [Li 2010](../../../../doc/paper_Li_2010),
[Hirschhorn 2019](../../../../doc/paper_Hirschhorn_2019), and
[Mohanty 2011](../../../../doc/paper_Mohanty_2011). The numerical transcription
was checked against these PDFs, including the artwork of Li Table 2. Full
bibliographic references appear in §9.

### What lies behind Li's assessment?

Li is an assessment of earlier diffusion measurements, not a new table of
individual experimental observations. Its §3.1 and Table 1 describe the inputs;
§4 explains the DICTRA fitting. The following provenance explains what the
published coefficients represent. We have inspected Li's account, not separately
reassessed the original experiments.

| Experimental information summarized by Li | Earlier sources in Li's reference list | How Li used it |
| --- | --- | --- |
| U self-diffusion in bcc U | Adda and Kirianenko [10]; Bochvar et al. [11] | Supports the U-in-U end member; Table 1 reports 1073–1323 K and 1053–1353 K, respectively |
| Zr impurity diffusion in bcc U | Fedorov et al. [14] | Supports the Zr-in-U end member; Table 1 reports 1073–1338 K |
| U impurity diffusion in bcc Zr | Fedorov et al. [15] | Li directly adopts its two-exponential expression; Table 1 reports 1173–1873 K |
| Zr self-diffusion in bcc Zr | Patil [12]; Lundy et al. [13] | Li reassesses the curved Arrhenius behavior with two exponentials; Table 1 reports 1200–1520 K and 1174–2020 K |
| U–Zr alloy interdiffusion | Pavlinov [17], Adda and Philibert [18], Shevchuk [19] | Given the highest weight in Li's assessment; the combined reported temperature coverage is 1223–1723 K |
| Additional alloy interdiffusion | Ogata et al. [16]; Akabori et al. [20] | Ogata's data receive lower weight; Li's discussion says Akabori's scattered data were excluded |

**The original numerical data adopted by this step are Li's published Table 2
parameters**, reproduced below. We do not claim to have recovered the raw
experimental datasets behind that assessment. We also do not need to repeat
Li's multi-dataset optimization to use the resulting functions. Pu-related and
ternary interaction terms disappear when the Pu fraction is zero and are not
inputs to this binary calculation.

## 3. Original diffusion formulas and coefficients

Li Eq. (1), with the magnetic factor omitted as in its nonmagnetic assessment,
and the grouping described immediately after it, gives:

$$

\beta_i=\frac{M_i^0}{RT}\exp\left(-\frac{Q_i^{\mathrm{act}}}{RT}\right)
=\frac{1}{RT}\exp\left(\frac{Q_i}{RT}\right),
\qquad Q_i=-Q_i^{\mathrm{act}}+RT\ln M_i^0 .

$$

Li Eq. (3) then gives the requested tracer diffusivity directly:

$$

D_i^*=RT\beta_i=\exp\left(\frac{Q_i}{RT}\right),
\qquad i\in\{U,\mathrm{Zr}\}.

$$

Thus Li's $Q_i$ is a **signed kinetic parameter containing both activation energy
and prefactor**, not a positive activation energy to be placed inside another
negative exponential. It is also unrelated to a heat of transport. As in Li's
SI parameterization, logarithms of diffusivities/prefactors refer to their
numerical values in $\mathrm{m^2/s}$. We use
$R=8.31446261815324\,\mathrm{J/(mol\,K)}$.

Reducing Li Eq. (2) to the U–Zr binary gives:

$$

Q_i(c,T)=(1-c)Q_i^U(T)+cQ_i^{\mathrm{Zr}}(T)
+c(1-c)\sum_{r=0}^{3}{}^rQ_i^{U,\mathrm{Zr}}(T)(1-2c)^r .

$$

The superscript on $Q_i^U$ or $Q_i^{\mathrm{Zr}}$ identifies the **host**; the
subscript identifies the **diffusing species**. The composition difference is
$x_U-x_{\mathrm{Zr}}=1-2c$. Reversing it changes the odd-order terms.

These are all twelve U–Zr expressions taken from **Li Table 2**. Values of
$Q$ are in $\mathrm{J/mol}$; coefficients multiplying $T$ have units
$\mathrm{J/(mol\,K)}$. All values are used as printed.

| Parameter | Diffusing U | Diffusing Zr |
| --- | --- | --- |
| $Q_i^U$ | $-107943.2-135.2T$ | $-68383.1-206.3T$ |
| $Q_i^{\mathrm{Zr}}$ | $RT\ln[3.6\times10^{-5}\exp(-242400/(RT))+5.3\times10^{-10}\exp(-82300/(RT))]$ | $RT\ln[3.2\times10^{-7}\exp(-167746/(RT))+1.14\times10^{-10}\exp(-73741/(RT))]$ |
| ${}^0Q_i^{U,\mathrm{Zr}}$ | $-23537.87-54.27T$ | $-277639.59+166T$ |
| ${}^1Q_i^{U,\mathrm{Zr}}$ | $312070.48-176.99T$ | $-81672.40+23.04T$ |
| ${}^2Q_i^{U,\mathrm{Zr}}$ | $-252306.31+187.94T$ | $-42148.42+36.49T$ |
| ${}^3Q_i^{U,\mathrm{Zr}}$ | $6979.57$ | $735973.01$ |

Table 2 attributes the U-in-Zr expression to Fedorov [15]; the other eleven
entries above are Li's assessed parameters. The two exponentials for a Zr host
represent the curved Arrhenius behavior described by Li, so replacing them by
one activation energy is an additional approximation.

For a familiar Arrhenius example, setting $c=0$ removes every interaction term:

$$

D_U^*(0,T)=\exp\left(-\frac{135.2}{R}\right)
\exp\left(-\frac{107943.2}{RT}\right)
\approx8.66991\times10^{-8}\exp\left(-\frac{107943.2}{RT}\right)\,\mathrm{m^2/s}.

$$

$$

D_{\mathrm{Zr}}^*(0,T)=\exp\left(-\frac{206.3}{R}\right)
\exp\left(-\frac{68383.1}{RT}\right)
\approx1.67573\times10^{-11}\exp\left(-\frac{68383.1}{RT}\right)\,\mathrm{m^2/s}.

$$

The first is U self-diffusion in bcc U. The second is the dilute Zr impurity
limit in bcc U. Neither alone describes an arbitrary U–Zr alloy composition.

## 4. How the diffusion data enter the later calculation

Hirschhorn Eq. (15) supplies the conversion used by PALM:

$$

M_c^\gamma=V_m c(1-c)\left[c\beta_U+(1-c)\beta_{\mathrm{Zr}}\right]
=\frac{V_m c(1-c)}{RT}\left[cD_U^*+(1-c)D_{\mathrm{Zr}}^*\right].

$$

Hirschhorn's reference molar volume is
$V_m=1.249\times10^{-5}\,\mathrm{m^3/mol}$ (p. 145). It is needed because PALM
uses free-energy density $f_\gamma=G_m^\gamma/V_m$ in $\mathrm{J/m^3}$, whereas
$G_m^\gamma$ is molar free energy. It is not a fitted diffusion parameter.
The input parameter `Vm_value` and Python argument `vm` allow the same volume
convention to be used on both sides.

For a single phase at uniform temperature, constant molar volume, and no
composition-gradient energy contribution, the step1_3 flux can be written as:

$$

\mathbf J_c=-M_c^\gamma\,\nabla w
=-M_c^\gamma\frac{\partial^2 f_\gamma}{\partial c^2}\,\nabla c
=-\widetilde D_\gamma\,\nabla c,
\qquad w=\frac{\partial f_\gamma}{\partial c}.

$$

Here $\mathbf J_c$ is the flux in the atom-fraction conservation equation, not a
molar flux. Consequently:

$$

\widetilde D_\gamma=M_c^\gamma\frac{\partial^2 f_\gamma}{\partial c^2}
=\underbrace{\left[cD_U^*+(1-c)D_{\mathrm{Zr}}^*\right]}_{D_{\mathrm{kinetic}}}
\underbrace{\frac{c(1-c)}{RT}\frac{\partial^2 G_m^\gamma}{\partial c^2}}_{\Phi\text{, thermodynamic factor}}.

$$

This is why a tracer coefficient cannot simply be substituted for the alloy
interdiffusion coefficient. In an ideal solution $\Phi=1$, so
$\widetilde D_\gamma=D_{\mathrm{kinetic}}$. For the actual nonideal free energy,
step1_1 supplies the curvature. The CSV column `D_kinetic_m2_s` is explicitly
**only the weighted tracer combination**, not an evaluated nonideal
interdiffusivity. In a spinodal region the curvature can even be negative;
positive tracer diffusivities and mobility do not guarantee positive
$\widetilde D_\gamma$.

At exactly $c=0$ or $c=1$, the reported $M_c^\gamma$ is zero because of its
$c(1-c)$ factor. This does not imply a zero dilute interdiffusivity: the ideal
free-energy curvature diverges at an endpoint and the product has a finite
limit. Do not evaluate that product as zero times an infinite numerical value.

Step1_3 uses `M_c_gamma` with the original Quaini gamma free energy from step1_1.
Li used Chevalier's U–Zr thermodynamics in its assessment (§4, pp. 224–225).
Therefore the combined Quaini–Li calculation is not an exact reproduction of
Li's interdiffusion curves, even when the tracer coefficients are transcribed
correctly. The existing step1_3 comparison is the place to assess that difference;
this step does not retune the kinetic parameters to hide it.

## 5. Regenerated data and what has been checked

The following values come from the MOOSE material evaluation. Every row uses
unmodified Li kinetics. All three diffusivity columns are in $\mathrm{m^2/s}$.
The complete CSV also includes both atomic mobilities and $M_c^\gamma$.

| $c_\gamma$ | $T$ ($\mathrm{K}$) | $D_U^*$ | $D_{\mathrm{Zr}}^*$ | $D_{\mathrm{kinetic}}$ | Why this state is included |
| --- | --- | --- | --- | --- | --- |
| 0.22 | 1100 | $2.209395\times10^{-13}$ | $1.347809\times10^{-14}$ | $5.911960\times10^{-14}$ | Original Plan.md mixed-state check |
| 0.44 | 974 | $9.534222\times10^{-15}$ | $1.552867\times10^{-16}$ | $4.282018\times10^{-15}$ | Original lower-temperature mixed-state check |
| 0 | 1100 | $6.491124\times10^{-13}$ | $9.484735\times10^{-15}$ | $9.484735\times10^{-15}$ | Li Fig. 2a,c comparison |
| 1 | 1100 | $6.561267\times10^{-14}$ | $3.938252\times10^{-14}$ | $6.561267\times10^{-14}$ | Check the other pure-host limit and its two-exponential expressions |
| 0.13 | 1223 | $1.108391\times10^{-12}$ | $1.954963\times10^{-13}$ | $3.141726\times10^{-13}$ | Alloy-side initial state of the step1_3 couple |

For example, the first row gives
$\beta_U=2.415720\times10^{-17}\,\mathrm{m^2\,mol/(J\,s)}$,
$\beta_{\mathrm{Zr}}=1.473674\times10^{-18}\,\mathrm{m^2\,mol/(J\,s)}$, and
$M_c^\gamma=1.385429\times10^{-23}\,\mathrm{m^5/(J\,s)}$.
These are calculated values, not new measurements.

**Numerical agreement.** The one-element input has `solve = false`; it evaluates
materials without solving a PDE. All **30/30** comparisons of the six existing
properties at the five states agree with the separate Python evaluation, using
`rtol = 1e-10`, `atol = 0`. Maximum relative error is `7.36e-15`.
This checks implementation consistency; both implementations share the same
published formulas and can therefore share a transcription mistake.

**Published-curve comparison.** These are the actual stored reference readings
from the black assessed curves in Li Fig. 2, not the red experimental symbols:

| Source, at $c=0$ and $T=1100\,\mathrm{K}$ | Digitized $\log_{10}(D^*/(\mathrm{m^2/s}))$ | Digitized $D^*$ ($\mathrm{m^2/s}$) | MOOSE $D^*$ ($\mathrm{m^2/s}$) | Absolute error (decade) |
| --- | --- | --- | --- | --- |
| Fig. 2a, U | $-12.18777769$ | $6.489665\times10^{-13}$ | $6.491124\times10^{-13}$ | 0.00009761 |
| Fig. 2c, Zr | $-14.02289436$ | $9.486492\times10^{-15}$ | $9.484735\times10^{-15}$ | 0.00008044 |

The estimated digitization uncertainty is 0.02 decade, approximately 4.7%.
The stored digits allow the extraction to be reproduced. The uncertainty
of the underlying experiment is unavailable from these readings.

[reference/li_fig2_1100K.csv](reference/li_fig2_1100K.csv) records the axis bounds
and sample positions in PDF points. [scripts/digitize.py](scripts/digitize.py) regenerates those
two readings directly from the original PDF's vector artwork, without importing
the mobility code. It maps the horizontal coordinate $10000/T=9.090909\ldots$
onto each panel and linearly interpolates the black curve. These readings are
independent of our equation evaluation, but **not independent experimental
validation of Li's assessment**. In particular, pure-U points do not test the
alloy interaction coefficients. Those coefficients were checked against the
printed table; diffusion-profile testing belongs to step1_3.

The functions evaluate the bcc phase, including metastable extrapolations. They
do not determine which phase is stable. The pure-Zr check at 1100 K is a bcc
end-member extrapolation below the self-diffusion datasets summarized above,
not a claim of stable bcc Zr at that temperature. The 974 K state is likewise a
model evaluation, not a new measurement or a blanket validity claim for every
composition. Agreement with two figure points cannot establish accuracy over
all temperatures and compositions.

## 6. How to use the result

Sample the five states in `moose`, then regenerate the material tables in
`analysis`. See the script reference below for the commands.

For diffusion coefficients at another state, import the module with
`PYTHONPATH=scripts` and use the following API.

```python
from gamma_mobilities import tracer_diffusivities

D_U, D_Zr = tracer_diffusivities(c_gamma=0.22, temperature=1100.0)
# m^2/s: 2.2093950625704187e-13, 1.3478091865682209e-14
```

The existing `evaluate(c_gamma, temperature, vm=...)` interface still returns
all six original properties, so the step1_3 analysis can continue to import it.
For a coupled simulation, reuse the `ADParsedMaterial` dependency chain in
[step1_2.i](step1_2.i) with the simulation's composition and temperature
variables. Kernels consume material properties directly. `ADMaterialRealAux`
and the sampled CSV are for inspection; they are not interpolated databases
used by the later solver.

| File | Intended use |
| --- | --- |
| `scripts/gamma_mobilities.py` | Direct evaluation of Li's functions and PALM conversions |
| `step1_2.i` | Reusable AD materials and a one-element evaluation input |
| `results/diffusion_coefficients.csv` | Main readable table of diffusion coefficients and chemical mobilities |
| `results/material_comparison.csv` | MOOSE–Python implementation checks |
| `results/paper_comparison.csv` | Two published-curve comparisons |
| `results/sign_checks.csv` | Chemical-mobility positivity and the separate thermal preview at three mixed states |
| `reference/li_fig2_1100K.csv` | Figure readings and their coordinate provenance |

## 7. Separate later-use note: thermal transport

No heat of transport is needed to obtain the coefficients in §3–5 or run the
isothermal step1_3 couple. It enters at step1_6, when a temperature gradient
adds another driving force. The old input already computed `M_T_gamma`; that
property remains available to preserve the existing interface. It has no
influence on `D_U_star_gamma`, `D_Zr_star_gamma`, or `M_c_gamma`.

Hirschhorn §2.1 explicitly cites Mohanty [34] for average gamma heats of
transport. Mohanty p. 212 supplies the following original numbers:

| Species | Mohanty's average, per atom | Converted using $N_A=6.02214076\times10^{23}\,\mathrm{mol^{-1}}$ | Value retained from Plan.md |
| --- | --- | --- | --- |
| U | $+2.5\times10^{-20}\,\mathrm{J}$ | 15055.3519 J/mol | 15060 J/mol |
| Zr | $-17.5\times10^{-20}\,\mathrm{J}$ | −105387.4633 J/mol | −105400 J/mol |

These are coarse published averages. The conversion digits are arithmetic,
not measurement precision. The retained Plan.md values are close rounded
approximations; no heat of transport is fitted in this step. Mohanty's separate
Arrhenius mobilities are not used: the diffusion kinetics remain Li's.

Mohanty Eq. (3) prints the molar-flux coefficient:

$$

M_Q=\frac{1}{V_m}c(1-c)
\left[\beta_U\widetilde Q_U^*-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^*\right].

$$

Hirschhorn Eq. (17) instead prints:

$$

M_{T,\mathrm{printed}}^\gamma=c(1-c)
\left[\widetilde Q_U^*\beta_U+\widetilde Q_{\mathrm{Zr}}^*\beta_{\mathrm{Zr}}\right].

$$

Plan.md §3.3 adopts Mohanty's **subtraction between the species terms** instead
of Hirschhorn's printed plus. With PALM's atom-fraction flux and consistently
molar mobilities/heats, the retained implementation is:

$$

M_T^\gamma=c(1-c)
\left[\beta_U\widetilde Q_U^*-\beta_{\mathrm{Zr}}\widetilde Q_{\mathrm{Zr}}^*\right],
\qquad \mathbf J_T=+M_T^\gamma\frac{\nabla T}{T}.

$$

The molar-flux factor $1/V_m$ is absent after conversion to atom-fraction flux.
Positive $M_T^\gamma$ gives a Zr thermal contribution toward higher temperature.
It is positive at all three mixed check states; at $(c,T)=(0.22,1100\,\mathrm{K})$
it is $8.908316\times10^{-14}\,\mathrm{m^2/s}$.

This is an **existing modeling decision in Plan.md**, not a correction established
by the present diffusion checks. The plan motivates it through Hirschhorn's
Fig. 7b and the reported direction of redistribution. The appropriate quantitative
comparison remains step1_8, with the published modifiers and an explicit sign
conversion. Using unscaled $M_c^\gamma$ and PALM's flux convention, the reported
heat-of-transport convention is
$\widetilde Q_{\mathrm{eff}}^*=-V_mM_T^\gamma/M_c^\gamma$ for interior compositions.
Do not treat today's positive-sign check as validation of that later comparison.

## 8. Decisions relative to Plan.md

This regeneration changes the presentation and the accessible outputs, while
retaining the numerical diffusion model. The following local decisions explain
the departures from the plan's original description of step1_2:

| Plan or earlier presentation | Regenerated step1_2 | Reason |
| --- | --- | --- |
| Earlier §1.4 limited the ReadMe to one page | This ReadMe includes the full adopted coefficient table, formulas, source chain, and uses | The requested provenance cannot be explained adequately by a source-name list |
| Step1_2 presents chemical and thermal mobility preparation together | Diffusion is the primary task; the thermal material is retained as a separate later-use preview | Heats of transport are unnecessary for isothermal diffusion and should not obscure it |
| Outputs mainly report comparisons of material properties | A direct diffusion-coefficient CSV and `tracer_diffusivities` function are provided | Makes the requested physical data easy to inspect and use |
| Three material check states | Add the pure-Zr limit and the step1_3 alloy-side state, for five states | Checks both host formulas and connects the output to its immediate use |
| Two figure readings with an archived extraction result | Retain the same readings and add a reproducible extraction script | Makes the original comparison data auditable without a new fitting exercise |

The 2026-11-02 audit updates the shared [Plan.md](../../../../doc/Plan.md) to reflect
this workflow and distinguish thermal assumptions from completed validation;
this section records the local clarification. Li's coefficients, the volume
convention, and the existing thermal sign choice are unchanged. All optimization
modifiers remain 1. Hirschhorn's approximate division of chemical mobility by
5, used with the later simplified free energies, is not applied here or in
step1_3. The 9.981 gamma mobility modifier belongs to step1_8. Neither is part
of the original diffusion data.

## 9. References

- W. Li, R. Hu, Y.-W. Cui, H. Zhong, H. Chang, J. Li, L. Zhou,
  “Computational study of atomic mobility for the bcc phase of the U–Pu–Zr
  ternary system,” *Journal of Nuclear Materials* **407** (2010), 220–227.
  [DOI: 10.1016/j.jnucmat.2010.10.035](https://doi.org/10.1016/j.jnucmat.2010.10.035).
- J. Hirschhorn, M. R. Tonks, A. Aitkaliyeva, C. Adkins,
  “A study of constituent redistribution in U–Zr fuels using quantitative
  phase-field modeling and sensitivity analysis,” *Journal of Nuclear Materials*
  **523** (2019), 143–156.
  [DOI: 10.1016/j.jnucmat.2019.05.053](https://doi.org/10.1016/j.jnucmat.2019.05.053).
- R. R. Mohanty, J. Bush, M. A. Okuniewski, Y. H. Sohn,
  “Thermotransport in γ(bcc) U–Zr alloys: A phase-field model study,”
  *Journal of Nuclear Materials* **414** (2011), 211–216.
  [DOI: 10.1016/j.jnucmat.2011.03.028](https://doi.org/10.1016/j.jnucmat.2011.03.028).

## Script reference and usage

Run the commands from this step directory. Use `moose` and the built PALM
executable for sampling. Use `analysis` for source extraction and comparison.
Extraction needs the local Li PDF and `pdftocairo`.

```bash
conda run --no-capture-output -n analysis python -B scripts/digitize.py
conda run --no-capture-output -n moose python -B scripts/run.py
conda run --no-capture-output -n analysis python -B scripts/analyze.py
```

Reuse the stored `reference/` CSV to skip extraction. When the sampled
`results/point_*_values_0000.csv` files are present, run analysis directly.
This step produces numerical tables. All generated files stay in this step.

| Script or module | Inputs, purpose, and outputs | Command or API |
| --- | --- | --- |
| `scripts/digitize.py` | Extracts two Li Fig. 2 points from the local PDF. Writes the vector source and calibrated readings in `reference/`. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py` |
| `scripts/run.py` | Samples the five material states in `step1_2.i`. Writes point CSVs and solver logs. Exposes the case points read by `scripts/analyze.py`. | `conda run --no-capture-output -n moose python -B scripts/run.py` |
| `scripts/analyze.py` | Reads saved point CSVs and source readings. Writes diffusion coefficients, implementation comparisons, thermal sign checks, and publication differences in `results/`. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py` |
| `scripts/gamma_mobilities.py` | Returns tracer diffusivities and related mobilities from composition and temperature. Called by analysis in Steps 1.2–1.3 and the kinetics modules in Steps 1.6–1.9. Writes no files. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from gamma_mobilities import tracer_diffusivities; print(tracer_diffusivities(.22, 1100))"`. See §6 for `evaluate`. |
