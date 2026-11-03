# Step 1.3 — Isothermal γ diffusion couple

**Simulation complete; paper validation passes 2/3 position checks.**

Adds the first PDE using the original Quaini γ energy from Step 1.1 and Li's
unmodified chemical mobility from Step 1.2. `ADSplitCHParsed` uses
`ADDerivativeParsedMaterial`; the energy expression is unchanged. No fitting,
thermotransport or multiphase factor `1/5` is applied.

Li 2010 Fig. 5b: Zr against U-13 at.% Zr, 1223 K, 120 h. The domain is
−1000 to +1000 µm with 1000 linear elements and natural zero-flux boundaries.
Initial Zr fractions are 0.999 and 0.13, joined by `tanh(x/2e-6)`.
The input uses SI units: metres, seconds, J/m³ for energy density and
m⁵/(J s) for chemical mobility.

| U atom fraction | Muller position (µm) | PALM (µm) | Tolerance (µm) | Result |
| --- | --- | --- | --- | --- |
| 0.1 | −184.97 | −145.13 | ±46.24 (25%) | PASS |
| 0.5 | −6.91 | +7.61 | ±10.00 | **FAIL** |
| 0.8 | +279.83 | +219.61 | ±69.96 (25%) | PASS |

References come from interpolating independently digitized experimental symbols
in `reference/muller_fig5b.csv`. Estimated reading uncertainty is 10 µm and
0.01 atom fraction; these are not experimental error bars. The 50% crossing is
distinct from the mass-balance Matano plane. No horizontal shift was fitted.

Maximum relative mass error is `2.31e-14` (limit `1e-6`); composition remains
between 0.129991 and 0.999001. Boltzmann–Matano inversion recovers
$\widetilde D=M_c^\gamma\,\partial^2f_\gamma/\partial c_\gamma^2$
within **2.20%** (limit 10%) over $0.2\le c_\gamma\le0.9$.
Its Matano plane is +0.392 µm. Refinement to 2000 elements and maximum
900 s steps changes the three crossings by less than 0.01 µm.

The 2026-11-02 audit found `end_time = 648000` (180 h) in the input, inconsistent
with this 120 h comparison. The default is restored to **432000 s** and both
meshes have been rerun. The previous input and outputs are preserved in
`results/archive_180h_before_audit/` as an exploratory run. Analysis now rejects
other durations and selects the final profile using the completed history's
output index, recording its filename in `summary.json`. A stale file's newer
modification time cannot cause it to be used instead.

The 10–80% width is 21.5% narrower than the measurements. Li used Chevalier
thermodynamics; this baseline uses Quaini. That model difference remains
documented, without changing parameters or tolerances to obtain a pass.

Run from this directory:

```bash
module load openmpi/5.0.10
conda run --no-capture-output -n moose python -B run.py
```

Add `--check-resolution` to repeat the refinement. Exit status 1 currently
means the paper criterion remains unmet; the solver reaches 120 h successfully.

**All generated Step 1.3 files stay in this directory**, including `reference/`,
`results/`, `.jitcache/`, `.mplconfig/` and `.cache/`. See
[profile comparison](results/profile_comparison.png), `results/summary.json`
and `reference/methods.txt`. The existing conda environment was unchanged.
`Plan.md` was updated to clarify the targets, AD material type and output paths,
and to record the unmet criterion.
