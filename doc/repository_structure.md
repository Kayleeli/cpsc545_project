# Repository structure

| Location | Purpose |
| --- | --- |
| `R/` | Data preparation, model definitions, CV, scoring and freeze checks |
| `R/report.R` | Shared report summaries, integrity checks and figure export |
| `R/paper_plots.R` | Earlier base-R paper figure layouts |
| `R/learning_figures.R` | Learning curves with the fixed-JASPAR baseline, shared by scripts 13-14 |
| `R/figure_theme.R` | Shared Arial theme, palette, labels and shapes for current paper figures |
| `R/validation.R` | Cached-score checks, chromosome summaries, bootstrap intervals and QC |
| `R/cv_inputs.R` | Record and verify saved CV inputs before selection |
| `R/frozen_source/` | Original source and dependency snapshots for checking historical frozen experiments |
| `scripts/01` through `03` | Pinned inputs, sequence preparation and chromosome split |
| `scripts/04` through `07` | Baseline model fits, empirical CV and mixture CV |
| `scripts/08_compare_bayesian_models_cv.R` | Bayesian CV and saved-CV provenance |
| `scripts/09_train_bayesian_models.R` | Select standalone Bayesian strengths and fit full-training models |
| `scripts/10_select_refit_freeze.R` | Verify saved CV, select settings, refit and freeze; no CV reruns |
| `scripts/11_evaluate_frozen_models.R` | Reserved-test evaluation after integrity checks |
| `scripts/12_report_results.R` | Saved-metric tables, figures and provenance |
| `scripts/13_paper_figures.R` | Alternative paper layouts |
| `scripts/14_validate_results.R` | Cached-score verification and exploratory sensitivity |
| `config/` | Pinned data, model settings and prespecified grids |
| `data/` | Local raw inputs, reference, prepared sequences and split membership |
| `data/prepared_data.zip` | Shared copy of the prepared inputs, peak data and motif; genome excluded |
| `data/prepared_data_manifest.json` | Archive and input checksums |
| `results/comparison/` | Historical training-CV outputs; not final-test results |
| `results/final_evaluation/` | Original frozen experiment and final outputs |
| `results/final_evaluation/report_figures/` | Current 183 mm figures, 600 dpi PNGs, vector exports and plotting manifests |
| `results/final_evaluation/paper_figures/` | Earlier layouts kept for comparison |
| `results/final_evaluation/validation_checks/` | Explicitly post hoc sensitivity tables and figures |
| `results/run_logs/` | Local execution logs, formatting snapshots and verification notes; ignored by Git |
| `results/reproduction_inputs/` | Local raw-input reproduction outputs; ignored by Git |
| `results/reproduction_run/` | Local fresh model and scoring replay; ignored by Git |
| `tests/` | Offline regression checks |
| `doc/` | Reproduction guide, workflow DAG and repository structure |
| `renv.lock` | Locked R/Bioconductor dependencies |

There are no analysis notebooks in this repository. Binary data, frozen models and score caches are local artifacts. Fresh reproduction directories are ignored and never overwrite the original experiment. See [Run the CTCF analysis](reproducible_result.md) for commands and output locations, and [the workflow DAG](workflow_dag.md) for the analysis design.

Run executable scripts from the repository root. Scripts 12 through 14 load their
reusable functions from `R/`. Original source snapshots are kept in
`R/frozen_source/` so historical frozen experiments can still be checked. Documentation stays local unless explicitly approved for a commit.
