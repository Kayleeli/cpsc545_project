# bayesian models

The two models use posterior means with the fixed JASPAR base probabilities as external prior information. They keep the existing symmetric smoothing, so `kappa = 0` recovers each current baseline. The strengths for the two models can differ.

For the PWM, the posterior probability at position i is `(count_i(b) + a + kappa_pwm * q_i(b)) / (N + 4*a + kappa_pwm)`, where `a` is `pwm_pseudocount` and `q` is the normalized external motif.

For the dinucleotide model, each conditional row uses `(count_i(previous, b) + d + kappa_dinucleotide * q_(i+1)(b)) / (row_total + 4*d + kappa_dinucleotide)`, where `d` is `dinucleotide_pseudocount`. The first-base distribution uses the same formula with the first-position counts and `q_1`. The prior is independent of the previous base; dependence comes from the training transition counts.

Use raw training counts in these formulas. The JASPAR matrix is normalized before use; its original count totals are not the shrinkage strength. Positive symmetric smoothing keeps unseen transition rows defined, including at zero shrinkage. Large strengths approach the external motif probabilities. These are posterior-mean models, not sampled posterior ensembles.

From aligned training instances, call `fit_bayesian_pwm()` or `fit_bayesian_dinucleotide()`. Pass the fitted object and equal-length sequence windows to `score_bayesian_model()` to scan all offsets on both strands. Scoring uses the same background likelihood ratio as the existing models.

For a full training-partition fit, supply both strengths explicitly:

```sh
Rscript scripts/08_train_bayesian_models.R 10 10
```

The numbers above are an execution example, not selected parameters. Choose each strength using training CV before using the saved models for final evaluation. The script supports `CTCF_CONFIG`, checks the motif checksum and training membership, and reads only `train.rds`. It saves the PWM and dinucleotide objects under `paths.models/bayesian`, including the prior, strength, background, raw counts and training provenance.

To compare both models through training-only CV, run:

```sh
Rscript scripts/09_compare_bayesian_models_cv.R
```

This uses the same sample-size-dependent seeds, grouped folds and PRROC metrics as scripts 06 and 07. It refits both models inside every fold for every value in `shrinkage_kappa`; it never loads the full-training model objects from script 08. It writes `bayesian_fold_metrics.csv`, `bayesian_pwm_metrics.csv`, `bayesian_dinucleotide_metrics.csv`, `bayesian_summary.csv` and `bayesian_cv_manifest.json` under `paths.comparison`. These small tables and their manifest can be committed alongside the baseline results. Model RDS files and input datasets stay local.

The grid tables are validation results, not final-test performance or unbiased estimates of a selected winner. Automatic parameter selection, selected-parameter refitting and final-test evaluation remain separate stages. None of the existing comparison tables are overwritten.

The manifest records repository-relative locations. External input/output folders are mapped to the repository's configured layout rather than publishing machine-specific paths. Input digests and the original source version still identify the actual run.

## where the files fit in the dag

Script numbers organise the runnable steps, not DAG block numbers. Comparison scripts refit within their folds; they do not depend on full-training fits from earlier scripts. Reusable model definitions live under `R/`; runnable steps live under `scripts/`.

| file | dag block | what it does |
| --- | --- | --- |
| `scripts/01_download_data.R` | 1. input data | gets the pinned input files |
| `scripts/02_prepare_sequences.R` | 2. sequence preparation | prepares positive and matched negative windows |
| `scripts/03_create_splits.R` | 2. sequence preparation | separates training and test chromosomes |
| `scripts/04_train_pwm.R` | 3. training and cv | trains the empirical pwm |
| `scripts/05_train_dinucleotide_markov.R` | 3. training and cv | trains the empirical dinucleotide model |
| `scripts/06_compare_pwm_dinucmarkov.R` | 3. training and cv | compares pwm and dinucleotide using grouped cv |
| `scripts/07_combined_evaluation.R` | 3. training and cv | scores mixture weights using grouped cv, not the final test set |
| `scripts/08_train_bayesian_models.R` | 3. training and cv | trains both bayesian models using supplied strengths |
| `scripts/09_compare_bayesian_models_cv.R` | 3. training and cv | compares both bayesian models across the strength grid using training-only cv |
| `R/bayesian_models.R` | shared model code | defines the estimators and batched scoring functions |

For the remaining stages, use names that say what runs, such as `10_select_and_refit_models.R`, `11_evaluate_test_set.R`, and `12_generate_results.R`. These are planned names, not scripts that exist yet. A script should use `cv` only when it actually does cross-validation, and `test_set` only when it performs the frozen final evaluation.
