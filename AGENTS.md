# PALM project instructions

These instructions supplement the contributor guidance in the parent workspace
and apply to work throughout this PALM repository.

## Scientific reproduction reports

- Present the calculated results, the corresponding source data, units, figures,
  differences, numerical diagnostics, and limitations. Explain the origin and
  intended use of the data and formulas.
- Do not invent reproduction-success criteria, acceptance thresholds, PASS/FAIL
  columns, pass counts, or an overall reproduction verdict unless the user
  explicitly requests them. Report discrepancies directly.
- Keep numerical solver tolerances, convergence controls, regression tests, and
  checks for malformed or incomplete data. They protect execution and data
  integrity; they are not criteria for agreement with a publication.
- A program must not exit unsuccessfully solely because a calculated value
  differs from a published result. Actual solver, input, or execution failures
  must still produce an error.

## Step directory structure and responsibilities

- Put every Python program and other executable helper script in a subdirectory
  of its step. Use `scripts/` for workflow programs and reusable modules, and
  `tests/` for tests. Do not leave `.py`, shell scripts, or compatibility wrappers
  in the step root. MOOSE `.i` input files and `ReadMe.md` may remain at the root.
- Separate source-data extraction, numerical preparation, simulation execution,
  numerical analysis, and plotting into modules/programs with clear purposes.
  For example: `scripts/digitize.py`, `scripts/thermodynamics.py`,
  `scripts/run.py`, `scripts/analyze.py`, and `scripts/plot.py`.
- Extraction writes source data and provenance to `reference/`. Plot source
  overlays from those stored coordinates in the plotting program.
- Execution may call the documented preparation module to build its inputs,
  then run the solver and save raw outputs/logs. It must not silently extract
  references, analyze results, or create figures.
- Analysis reads completed outputs and writes numerical tables and summaries.
  Plotting reads saved analysis/reference data and writes figures. Each must be
  usable independently without rerunning the solver or extracting source data.
- A separate, explicitly named orchestration program may call these components
  when useful; it must not duplicate their implementation or hide its actions.
- Resolve paths relative to the step directory using the script location, so
  moving scripts into subdirectories does not change input/output locations.
  Keep generated data, figures, logs, and caches inside the owning step.

## Required final section of every affected ReadMe

End the corresponding `ReadMe.md` with a script reference. List every maintained
script, Python module, and test in that step, including helpers without a command
line entry point. For each, give its purpose, inputs, outputs or side effects,
and exact invocation from the step directory. For library-only modules, show
the import/API usage and identify their callers. State the required environment,
workflow order, optional flags, and how to regenerate plots from existing data.
Keep this final section synchronized whenever a script is added, moved, renamed,
or its behavior changes.

## Scope of the 2026-11-06 migration

This migration covers Step1_4, Step1_5, and subsequent work. Step1_1 through
Step1_3 and their backups are explicitly excluded from this revision: preserve
their files and existing layout. This exception applies only to the present migration. Future requested work
in any step must follow the structure and documentation rules above; do not
reorganize unrelated steps as a side effect.

## Markdown mathematics

Use `$...$` for inline math. Display formulas use `$$` on separate lines, with a
blank line immediately inside each delimiter and the complete formula in between.
Keep LaTeX commands inside math delimiters; use backticks for file names,
commands, and parameters. After editing Markdown, check all occurrences of
fraction, beta, and nabla commands for proper math delimiters. Use whole-cell
math delimiters for mathematical table cells and roman units inside math.
