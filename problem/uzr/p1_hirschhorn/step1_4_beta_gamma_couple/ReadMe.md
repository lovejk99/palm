# Step 1.4 — Isothermal β/γ KKS diffusion couple

The two mobility cases reach 16.5 h. The fitted-mobility calculation gives an
interface position of 261.04 µm, compared with 263 µm in the experiment.
The tables below present the calculated and published values and their
differences; no reproduction acceptance threshold or pass/fail verdict is used.

## Model and source data

This case follows [Hirschhorn 2020](../../../../doc/paper_Hirschhorn_2020), §§3–4:
1023.15 K, 1000 linear elements over −161 to 839 µm, an initial interface at
339 µm, and zero-flux boundaries. Interface width is 10 µm, energy 1 J/m²,
shape constant 2.94 and phase mobility 1e-9 m³/(J s). Standard KKS kernels
use the high-order interpolation function.

Thermodynamics uses Step1_1's original Quaini energies with the paper's beta
interaction parameter 21500 J/mol and molar volume 1.309e-5 m³/mol.
The gamma-U unary uses the branch below 1049 K. Mobilities are the published
fitted Eqs. 15–16. The second calculation replaces only gamma mobility with
Li's expression, following Hirschhorn's Fig. 7. There is no thermotransport.

The calculated equilibrium compositions are 0.020095/0.039596; the paper
describes approximately 0.02/0.04. The original 27000 J/mol case gives
0.006553/0.022510 and remains available through Step1_1's unchanged functions.
The preparation script reports both tie-lines and their numerical differences.

Table 1 values are transcribed into `reference/table1.csv`. The two published
Fig. 7 calculation curves, source image, pixel coordinates and extraction
decisions are retained in `reference/`. See [reference methods](reference/methods.txt).
The published mobilities were fitted to this experiment, so these comparisons
describe reproduction of that fitted model rather than an independent prediction.

## Results and numerical diagnostics

| Table 1 quantity | Experiment | Paper simulation | PALM | Absolute difference from experiment |
| --- | --- | --- | --- | --- |
| Interface position (µm) | 263 | 260 | 261.04 | 1.96 |
| Peak flux (10⁻⁶ µm/s) | 40 | 41 | 40.22 | 0.22 |
| Effective beta diffusivity (10⁻¹⁵ m²/s) | 60 | 67 | 66.79 | 6.79 |
| Effective gamma diffusivity (10⁻¹⁵ m²/s) | 30 | 33 | 32.05 | 2.05 |

Flux and diffusivities use Boltzmann–Matano Eqs. 17–21, excluding the interface
between `phi = 0.01` and `0.99`. The Matano plane is 339.00 µm.
The Li-gamma case gives composition crossings at 340.35, 371.15 and 389.35 µm
for `c = 0.08, 0.12, 0.16`, compared with 339.56, 370.81 and 388.68 µm in the
digitized Fig. 7 curve. Their absolute differences are 0.80, 0.34 and 0.67 µm.

Both runs have maximum relative mass error `2.78e-15`. Normalized assembled
KKS residuals are at most `6.5e-15`. The fitted-mobility run's nodal
discrepancies are `1.52e-4` in composition and 0.739 J/mol in chemical
potential; weak finite-element residuals and nodal interpolation discrepancies
are reported separately. The largest transient phase overshoot is `7.19e-7`.
Initial pure U is approximated by `c = 1e-8` so the mixing logarithms are finite.

[Results](results/summary.json) include the numerical diagnostics and comparison
values. [Baseline plots](results/baseline_comparison.png) and
[the mobility comparison](results/dictra_comparison.png) show the profiles.
These numerical values are retained after the 2026-11-06 script reorganization.
Solver tolerances remain execution controls, not paper-agreement criteria.

## Workflow

Run these commands from this step directory using the existing PALM executable
and conda environment `moose`:

```bash
conda run --no-capture-output -n moose python -B scripts/run.py
conda run --no-capture-output -n moose python -B scripts/analyze.py
conda run --no-capture-output -n moose python -B scripts/plot.py
```

The execution script prepares initial conditions and runs both mobility cases.
Analysis and plotting are separate: to regenerate figures from completed
analysis, run only `scripts/plot.py`. If the source extraction needs rebuilding,
run `scripts/digitize.py` before analysis. Reference CSVs are otherwise reusable.
MUMPS LU handles the KKS system's zero diagonal blocks. All generated data,
figures, logs and caches stay inside this step.

The former root-level Python files have moved into `scripts/`. The former
`run.py --analyze-only` operation is now the explicit `scripts/analyze.py`
command followed by `scripts/plot.py`. Commands return errors for execution or
data problems, not for differences from the paper. Previous programs and reports
are preserved under `results/archive_before_script_layout_2026_11_06/` for
traceability; their historical verdicts are superseded by the current reports.

## Scripts: purpose and usage

Every command below is run from this step directory. Extraction, execution,
analysis and plotting can be invoked independently.

| Script/module | Function and inputs | Outputs or side effects | Usage |
| --- | --- | --- | --- |
| `scripts/digitize.py` | Extract Fig. 7 source artwork and colored curves from the local Hirschhorn 2020 PDF | Source image, coordinate CSVs and selected comparison positions in `reference/`; no plots or simulation | `conda run --no-capture-output -n moose python -B scripts/digitize.py` |
| `scripts/thermodynamics.py` | Evaluate energies and common tangents; solve initial KKS partition using Step1_1's imported functions | `results/initial_conditions.csv` and `thermodynamic_check.json`; also provides `energy`, `tie_line`, `partition` and `prepare` to execution/analysis | `conda run --no-capture-output -n moose python -B scripts/thermodynamics.py`; `scripts/run.py` also calls `prepare()` |
| `scripts/run.py` | Prepare initial data and execute both `step1_4.i` mobility cases | Raw solver CSV/Exodus outputs and logs in `results/`; no analysis or plotting | `conda run --no-capture-output -n moose python -B scripts/run.py` |
| `scripts/analyze.py` | Read completed histories/profiles and reference CSVs; compute KKS diagnostics, fluxes, diffusivities and differences | Per-case analysis CSVs, comparison CSVs and `results/summary.json`; no solver execution or plots | `conda run --no-capture-output -n moose python -B scripts/analyze.py` |
| `scripts/plot.py` | Read saved analysis/reference data and the extracted source image | Baseline and mobility-comparison PNG/PDF files in `results/`, plus `reference/digitization_overlay.png` | `conda run --no-capture-output -n moose python -B scripts/plot.py`; add `--reference-only` to draw only the extraction overlay |
