# Step 1.3 — Isothermal γ diffusion couple

**Numerical checks pass; quantitative agreement with the experimental profile
has not been established.** The earlier “2/3 position checks pass” statement
used unsupported, unequal acceptance thresholds and is withdrawn (2026-11-06).

Adds the first PDE using the original Quaini γ energy from Step 1.1 and Li's
unmodified chemical mobility from Step 1.2. `ADSplitCHParsed` uses
`ADDerivativeParsedMaterial`; the energy expression is unchanged. No fitting,
thermotransport or multiphase factor `1/5` is applied.

Li 2010 Fig. 5b: Zr against U-13 at.% Zr, 1223 K, 120 h. The domain is
−1000 to +1000 µm with 1000 linear elements and natural zero-flux boundaries.
Initial Zr fractions are 0.999 and 0.13, joined by `tanh(x/2e-6)`.
The input uses SI units: metres, seconds, J/m³ for energy density and
m⁵/(J s) for chemical mobility.

## Position errors and their interpretation

Let $u$ be U atom fraction and $x(u)$ the position where the profile reaches it.
The reference position is interpolated between adjacent experimental symbols;
the simulated position is interpolated between adjacent computed nodes.
The reported position error is

$$

e_x(u)=\lvert x_{\mathrm{PALM}}(u)-x_{\mathrm{reference}}(u)\rvert.

$$

| U atom fraction | Muller position (µm) | PALM (µm) | Absolute position error (µm) | Error / experimental 0.1-to-0.8 width |
| --- | --- | --- | --- | --- |
| 0.1 | −184.97 | −145.13 | 39.84 | 8.57% |
| 0.5 | −6.91 | +7.61 | 14.52 | 3.12% |
| 0.8 | +279.83 | +219.61 | 60.23 | 12.96% |

The middle crossing is the closest of these three comparisons. Its separation
is $7.61-(-6.91)=14.52\,\mathrm{\mu m}$. The two outer discrepancies are
larger. For the last column, every row uses the same experimental length,
$W_{\mathrm{reference}}=x(0.8)-x(0.1)=464.80\,\mathrm{\mu m}$, rather than
dividing by the magnitude of its own coordinate. This gives a consistent scale
and is unchanged by translating the coordinate origin. It is a descriptive
error measure, not a new acceptance threshold.

### Where the previous tolerances came from

The previous Plan assigned 25% of the absolute reference position to the outer
crossings and an absolute 10 µm tolerance to the middle crossing. `digitize.py`
then wrote these choices into `reference/key_positions.csv`; `analyze.py`
declared a row passed when its absolute error was no greater than that value.
Thus the former arithmetic was:

- At $u=0.1$, $0.25\times184.97=46.24\,\mathrm{\mu m}$; the 39.84 µm error was smaller.
- At $u=0.5$, the assigned limit was 10 µm; the 14.52 µm error was larger.
- At $u=0.8$, $0.25\times279.83=69.96\,\mathrm{\mu m}$; the 60.23 µm error was smaller.

These limits were agent-selected planning choices. They were not reported by
Li or derived from Muller's experimental uncertainties, a numerical error
estimate, or a stated application accuracy requirement. In particular, there
was no documented justification for choosing 25%. Mixing these relative and
absolute rules made the smaller central discrepancy fail while allowing the
larger outer discrepancies to pass. The labels followed the code, but they did
not justify a claim of satisfactory experimental agreement.

The current source CSV contains positions and the separately identified
reading estimate; the analysis reports errors without per-position pass/fail
labels. A scientific acceptance threshold remains to be justified from
measurement uncertainty and/or an application accuracy requirement, using a
consistent metric. We have not chosen a new number to change the verdict.

References come from interpolating independently digitized experimental symbols
in `reference/muller_fig5b.csv`. Estimated reading uncertainty is 10 µm and
0.01 atom fraction; these are not experimental error bars or a complete
uncertainty for an interpolated crossing. The latter also depends on the local
curve slope, composition-reading error and interpolation between symbols.
The original Muller article has not been consulted. The 50% crossing is
distinct from the mass-balance Matano plane. No horizontal shift was fitted.

The simulated 0.1-to-0.8 width is 364.74 µm, versus 464.80 µm in the digitized
measurements: a shortfall of 100.06 µm, or **21.53%**. The simulated profile is
substantially narrower even though its middle crossing lies closer to the
reference. This discrepancy remains unresolved. Li used Chevalier
thermodynamics; this baseline uses Quaini. That is a model difference to
investigate, not evidence that it alone explains the discrepancy.

## Numerical verification

Maximum relative mass error is `2.31e-14` (limit `1e-6`); composition remains
between 0.129991 and 0.999001. Boltzmann–Matano inversion recovers
$\widetilde D=M_c^\gamma\,\partial^2f_\gamma/\partial c_\gamma^2$
within **2.20%** (limit 10%) over $0.2\le c_\gamma\le0.9$.
Its Matano plane is +0.392 µm. Refinement to 2000 elements and maximum
900 s steps changes the three crossings by less than 0.01 µm.

The 2026-11-02 audit found `end_time = 648000` (180 h) in the input, inconsistent
with this 120 h comparison. The default is restored to **432000 s** and both
meshes have been rerun. The previous input and outputs are preserved in
`results/archive_180h_before_audit/` as an exploratory run. Default analysis rejects
other durations; use `--exploratory` as described below to plot them. Analysis
selects the final profile using the completed history's
output index, recording its filename in `summary.json`. A stale file's newer
modification time cannot cause it to be used instead.

The historical assessment and scripts are preserved in
`results/archive_tolerances_2026_11_06/`. The current analysis reports the
observed position differences and tracks conservation and Boltzmann–Matano
consistency in `numerical_checks_passed`.

## Script reference and usage

Run the commands from this step directory. Use `moose` and the built
`palm-opt` for execution. Use `analysis` with NumPy for digitization and
analysis, and Matplotlib for plotting.

```bash
module load openmpi/5.0.10
conda run --no-capture-output -n moose python -B scripts/run.py
conda run --no-capture-output -n analysis python -B scripts/analyze.py
conda run --no-capture-output -n analysis python -B scripts/plot.py
```

Use `end_time = 432000` in `step1_3.i` for a 120 h comparison. For an
exploratory duration such as 180 h, set `end_time = 648000`, run the same
solver command and add `--exploratory` to the analysis command. The plot
automatically labels the simulation duration and the 120 h reference.
Add `--check-resolution` to the solver command to run the 2000-element
refinement. Analysis compares saved baseline and refinement profiles at
matching durations.

Run only `scripts/plot.py` in `analysis` to redraw the figures from saved
tables. If only raw solver data are available, run `scripts/analyze.py` first
with the appropriate duration flag. When analysis saves its tables and reports
a numerical check failure, run the plotting command separately to inspect the
curves. A shell chain joined with `&&` stops at the nonzero analysis exit.
Re-extract only when the reference coordinates need rebuilding. The plot,
tables, logs and caches stay in this step directory.

| Script or test | Inputs, purpose, and outputs | Command |
| --- | --- | --- |
| `scripts/digitize.py` | Reads `reference/li_fig5_page.svg` and writes Muller symbols, the Li curve, and interpolated crossing coordinates to `reference/`. Recreate the SVG if needed with `pdftocairo -f 5 -l 5 -svg ../../../../doc/paper_Li_2010 reference/li_fig5_page.svg`. | `conda run --no-capture-output -n analysis python -B scripts/digitize.py` |
| `scripts/run.py` | Executes `step1_3.i`. Writes raw histories, matching nodal profiles, Exodus output and logs in `results/`. | `conda run --no-capture-output -n moose python -B scripts/run.py`. Add `--check-resolution` for refinement. |
| `scripts/analyze.py` | Reads completed histories and profiles plus reference crossings. Writes position, profile, diffusivity and optional refinement tables and `summary.json`. A failed numerical check or invalid input produces a nonzero exit status. `scripts/plot.py` reuses its `load_csv(path)` reader. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py`. Add `--exploratory` for durations other than 120 h. |
| `scripts/plot.py` | Reads `final_profile.csv`, `matano_comparison.csv`, `summary.json` and saved source coordinates. Writes `profile_comparison.png`, `profile_comparison.pdf` and `matano_comparison.png` in `results/`. | `conda run --no-capture-output -n analysis python -B scripts/plot.py` |
| `tests/test_analyze.py` | Tests duration checks, matching-profile selection and position differences. Temporary fixtures are created in `.cache/` and removed after testing. | `conda run --no-capture-output -n analysis python -B -m unittest discover -s tests -v` |
