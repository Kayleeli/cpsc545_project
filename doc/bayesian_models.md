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

This implements the two model estimators and their scoring. Automatic CV selection and final-test evaluation are separate workflow stages. The existing comparison scripts and their result tables are unchanged.

## where the files fit in the dag

Script numbers give execution order, not DAG block numbers. Reusable model definitions live under `R/`; runnable steps live under `scripts/`.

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
| `R/bayesian_models.R` | shared model code | defines the estimators and batched scoring functions |

For the remaining stages, use names that say what runs: `09_tune_model_parameters_cv.R`, `10_refit_selected_models.R`, `11_evaluate_test_set.R`, and `12_generate_results.R`. These are planned names, not scripts that exist yet. A script should use `cv` only when it actually does cross-validation, and `test_set` only when it performs the frozen final evaluation.
