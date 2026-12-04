# Project instructions for Claude

## What this repository is
Analysis code for a proteomics paper (manuscript and supplementary material in `paper/`,
not tracked by git). The repository is being cleaned up for publication: the goal is
to keep only the code needed to reproduce the analyses, figures and tables in the paper and supplementary,
and to make it clear and runnable.

Languages: mostly R, plus Python and bash.
- R: run scripts with `Rscript code/<name_of_script.R>` from `R/`. Packages are installed. Clear environment and restart R session between each script run due to package conflicts.
- Python: this code can be left as is and does not need to be changed
- Bash: this code can be left as is and does not need to be changed
- Pipeline order: 01_qc.R → 02_exploratory_data_analysis.R → 03_imputation.R → 04_differential_abundance.R → 05_AUROC_biomarker_ID.R → 06_functional_enrichment.R -> 07_maniscrupt_figures.R -> 07b_supplementary_figures.R
- R function scripts (00_functions.R and 00_imput_functions.R): these contain all functions used in the analysis, unused functions can be removed, 00_imput_functions.R may not be used at all

## The data is SIMULATED. Read this before running anything.
- All MaxQuant input under `R/raw/dstl_bhi` and `R/raw/dstl_chl` is synthetic. It has the same file formats and columns
  as the real data but random values. Results will NOT match the paper: numbers,
  significant proteins, pathways and figure appearance will all differ. This is expected.
- The public validation datasets in `R/raw/PXD002955` and `R/raw/PXD002961` are real public data.
- Success means each script runs to completion and writes every output file the paper
  uses. Do not judge success by whether results look like the paper.
- `simulated_data <- TRUE` in `<settings file>` loosens some significance thresholds so
  downstream steps have something to work with. Do not change these thresholds, and do
  not set the flag to FALSE.
- Never look for, request or read real data. If a script refers to a file that doesn't
  exist, report it; don't search the filesystem outside this repository.

## Errors you must NOT fix
Some scripts fail on simulated data and work on the real data. Do not "fix" them, add
workarounds, wrap them in tryCatch, or change their parameters.

Known failures:
- `04_differential_abundance.R` (line 423-439): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>`. Cause: `no proteins were sig DA in both zero and RF in the simulated data`.
- `04_differential_abundance.R` (line 449-456): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>`, Cause: `no proteins flipped between zero and minprob in the simulated data` 
- `07b_supplementary_manuscript_figures.R` (line 330-356): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>` Cause: `no sign-flipped rf proteins remained significant in simulated data`
- `07b_supplementary_manuscript_figures.R` (line 367-393): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>` Cause: `no sign-flipped mp proteins remained significant in simulated data`
- `07b_supplementary_manuscript_figures.R` (line 396-5499): `<Error in `combine_vars()`:! Faceting variables must have at least one value.>` Cause: `Unsure, likely due to differing numbers of proteins in the list. Leave it and I will debug with my real data later`

`baseline_errors.md` (written in Phase 0) is the authoritative list. How to handle errors:
1. The error is in `baseline_errors.md` → expected. Leave it, note it, and continue
   with the next script if possible.
2. The error is new since the baseline → your changes caused it. Fix it by restoring
   what you removed or changed, not by changing the analysis.
3. You're unsure → stop and ask me.

## What you may and may not change
Allowed:
- Delete scripts, functions, chunks and commented-out code that no paper output depends on.
- Delete exploratory analyses that didn't make it into the paper.
- Tidy file and folder organisation, and fix paths affected by moving files.
- Add comments, a README and environment files.

Not allowed without asking me first:
- Changing any analysis logic, parameters, thresholds, filters, random seeds, package
  choices or statistical methods, even if they look wrong or suboptimal. Tell me
  instead.
- "Improving" or refactoring code that works. Stick to my code style.
- Deleting anything you're not sure about. List it as uncertain instead.
- Installing or upgrading packages.

## Working practices
- Commit after each logical step with a clear message, so each change can be reviewed and
  reverted on its own.
- Never commit anything in `paper/`, real data, or generated outputs.
- When you find something that looks like a bug in the analysis, don't fix it. Add it
  to `NOTES_FOR_KIRSTY.md` with the file, line and why.