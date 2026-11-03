# Step 1.4 — Isothermal β/γ KKS diffusion couple

**Complete: all four experimental targets and the Fig. 7 mobility check pass.**

Adds a moving beta/gamma interface to the diffusion model, using standard KKS
kernels and the high-order interpolation function. The case follows
[Hirschhorn 2020](../../../../doc/paper_Hirschhorn_2020), §§3–4:
1023.15 K, 16.5 h, 1000 linear elements over −161 to 839 µm, initial interface
at 339 µm, and zero-flux boundaries. Interface width is 10 µm, energy 1 J/m²,
shape constant 2.94 and phase mobility 1e-9 m³/(J s).

Thermodynamics uses Step 1.1's original Quaini energies with the paper's beta
interaction parameter **21500 J/mol** and molar volume **1.309e-5 m³/mol**.
The gamma-U unary uses the branch below 1049 K. Mobilities are the published
fitted Eqs. 15–16; no new fitting or thermotransport is added. Step 1.1's original
27000 J/mol case is preserved. The equilibrium compositions 0.020095/0.039596
pass the paper's approximate 0.02/0.04 check within ±0.005.

The 2026-11-02 audit reran both mobility cases and reproduced all checks below.
Because the published fitted mobilities were calibrated to this experiment,
the Table 1 agreement is a reproduction check, not an independent prediction.

| Table 1 quantity | Experiment | Paper simulation | PALM | Tolerance | Result |
| --- | --- | --- | --- | --- | --- |
| Interface position (µm) | 263 | 260 | 261.04 | ±10 | PASS |
| Peak flux (10⁻⁶ µm/s) | 40 | 41 | 40.22 | ±6 | PASS |
| Effective beta diffusivity (10⁻¹⁵ m²/s) | 60 | 67 | 66.79 | ±15 | PASS |
| Effective gamma diffusivity (10⁻¹⁵ m²/s) | 30 | 33 | 32.05 | ±7.5 | PASS |

Flux and diffusivities use Boltzmann–Matano Eqs. 17–21, excluding the interface
between `phi = 0.01` and `0.99`. The Matano plane remains 339.00 µm.
Replacing only gamma mobility with Li's form gives Fig. 7 composition crossings
at 340.35, 371.15 and 389.35 µm for `c = 0.08, 0.12, 0.16`, against digitized
339.56, 370.81 and 388.68 µm; all pass ±10 µm. See
[reference methods](reference/methods.txt) and [comparison](results/dictra_comparison.png).

Both runs conserve mass within `2.78e-15`. Normalized assembled KKS residuals
are below `6.5e-15` (limit `1e-8`). These are weak finite-element constraints:
baseline nodal discrepancies are `1.52e-4` in composition and 0.739 J/mol in
chemical potential. They are reported separately, without clipping.
The maximum transient `phi` overshoot is `7.19e-7` (allowance `1e-6`);
`0 < c < 1` throughout. Initial pure U uses `c = 1e-8` for finite logarithms.

Run from this directory:

```bash
module load openmpi/5.0.10
conda run --no-capture-output -n moose python -B run.py
```

This runs both mobility cases and writes [validation results](results/summary.json).
Use `--analyze-only` to reuse completed runs. MUMPS LU is selected because native
PETSc LU encountered a zero pivot in the KKS system; no environment was changed.
**All generated files stay inside this Step 1.4 directory**, including
`reference/`, `results/`, `.jitcache/`, `.mplconfig/` and `.cache/`.
`Plan.md` was updated with the results, solver choice and weak-form KKS check.
