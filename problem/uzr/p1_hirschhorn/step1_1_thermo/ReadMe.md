# Step 1.1 — Free-energy materials

This step prepares the simplified and original free energies for later simulations.
It adds material functions and their first two composition derivatives, with no PDE.

Sources: [Plan.md](../../../../doc/Plan.md) §3.1, §3.3, Step 1.1 and Appendix A;
[Hirschhorn 2019](../../../../doc/paper_Hirschhorn_2019) Eqs. 18–19 with the plan's corrections;
[Quaini 2018](../../../../doc/paper_Quaini_2018#page=20) Appendix D, pp. 123–125.
Unary coefficients come from the archived official PURE5.1 database:
[functions](../../../../doc/unary_audit/PURE5funct_SEQ.TDB) and
[phase parameters](../../../../doc/unary_audit/PURE5param.TDB), identified per row in Appendix A.

| Description | MOOSE energy-density properties |
| --- | --- |
| Simplified Hirschhorn | `f_simplified_alpha_beta`, `f_simplified_gamma` |
| Original Quaini | `f_original_alpha`, `f_original_beta`, `f_original_gamma` |

The combined α/β energy is named `alpha_beta`; individual phases use
`alpha`, `beta` and `gamma` consistently in Python and MOOSE.

`step1_1.i` contains all five `DerivativeParsedMaterial` definitions and their shared
unary energies. Copy the required material blocks, including their unary dependencies,
into later inputs; couple `c` to the corresponding phase concentration when using KKS.

Composition `c` is Zr atom fraction and `T` is in K. Unary energies are in J/mol;
phase energies use $f=f_{\mathrm m}/V_m$ in J/m³, with
$V_m=1.249\times10^{-5}\,\mathrm{m^3/mol}$. Change `Vm_value` when a later step requires
a different volume. Derivatives have the same units because `c` is dimensionless.
Use `0 < c < 1`; the common unary temperature range is `298.15 <= T < 2128 K`.
Only simplified γ mixing terms use `Tref_value = 1010 K`; all unary terms use actual
temperature. Original β uses 27000 J/mol, as required in this step.

The one-element input exposes unary energies, phase energies and their first two
composition derivatives using `MaterialRealAux`. `scripts/free_energies.py` evaluates the
phase equations with analytic composition derivatives.

**Re-verified against Appendix A on 2026-11-02:**

| Check | Result | Maximum absolute error |
| --- | --- | --- |
| Appendix A, Python and parsed MOOSE expressions against PURE5; all eight branches | 56/56 PASS | 0 J/mol |
| Actual MOOSE unary outputs against PURE5 | 75/75 PASS | 5.82e-11 J/mol |
| Five phase energies and composition derivatives: MOOSE against Python | 225/225 PASS | 9.54e-6 J/m³ |

The 15 material points include the original three (`c,T`: `0.02,900`, `0.22,950`,
`0.67,1023.15`), plus `c = 0.22` at 298.15, 1223 and 2127.999 K and at each uranium
breakpoint (941.5, 955, 1049 K) and ±0.001 K around it. The original 45 checks pass
within this run. Unary tolerance is `1e-7 J/mol`; phase tolerance remains
`rtol = 1e-10`, `atol = 1e-3 J/m³`. Maximum phase relative error is `6.45e-15`.
**No energy coefficient or expression required correction.** The 2026-11-02
audit updates `Plan.md` to describe the implemented checks and corrects the
molar-versus-volume chemical-potential units in [qa.md](qa.md).
These results verify source consistency and implementation; they do not validate
the alloy phase diagram. Diffusion and KKS validation remain in later steps.

## Script reference and usage

Run the commands from this step directory. Use the built PALM executable and
its Open MPI module in `moose` for material sampling. Use `analysis` with NumPy
to regenerate the comparison tables from the saved samples.

```bash
module load openmpi/5.0.10
conda run --no-capture-output -n moose python -B scripts/run.py --verify-unaries
conda run --no-capture-output -n analysis python -B scripts/analyze.py --verify-unaries
```

Omit `--verify-unaries` from both commands for the three-point workflow.
Skip the runner when the sampled CSVs already exist. This step produces
numerical tables. All generated files, including raw samples, logs, and
provenance, stay in `results/` or `results/reverification/`. MOOSE may also
write `.jitcache/`. The unary audit reads the shared `doc/unary_audit/` sources.

| Script or module | Inputs, purpose, and outputs | Command or API |
| --- | --- | --- |
| `scripts/run.py` | Samples the material properties in `step1_1.i`. Writes point CSVs and solver logs. Exposes the case points read by `scripts/analyze.py`. | `conda run --no-capture-output -n moose python -B scripts/run.py`. Add `--verify-unaries` to sample 15 points in `results/reverification/`. |
| `scripts/analyze.py` | Compares saved samples to Python. Writes `comparison.csv`. For unary verification it calls the shared source audit and writes source-audit outputs, `unary_comparison.csv` and `verification_summary.json`. | `conda run --no-capture-output -n analysis python -B scripts/analyze.py`. Add `--verify-unaries` for the 15-point data. |
| `scripts/free_energies.py` | Evaluates energy density and its first two composition derivatives in J/m³ from phase, Zr fraction and temperature in K. Used by the shared unary audit, Step 1.1 analysis, Step 1.3 analysis and thermodynamic modules in Steps 1.4–1.9. Returns values without writing files. | `PYTHONPATH=scripts conda run --no-capture-output -n analysis python -B -c "from free_energies import evaluate; print(evaluate('simplified_gamma', .22, 950))"` |
