# laptop replication

Run commands from the repository root using R 4.5.0. On Windows, `Rscript` may need its full path: `C:\Program Files\R\R-4.5.0\bin\Rscript.exe`. The project `.Rprofile` activates its isolated renv library.

```r
renv::restore(prompt = FALSE)
```

If restore needs to compile packages, install Rtools45. On this laptop, exact-version binaries were already available in the existing R user library. To copy/link available packages into the project library before restoring the remaining pinned versions, run this from a vanilla R session at the repository root:

```r
sources <- .libPaths()
source("renv/activate.R")
renv::hydrate(sources = sources, prompt = FALSE)
renv::restore(prompt = FALSE)
```

This retains the lockfile versions; restore resolves any hydrated version differences. The lockfile includes PRROC 1.4 for the evaluation code. `renv::status()` can report installed/recorded packages as unused because the inherited lockfile also includes plotting packages; that differs from missing or mismatched package versions.

```sh
Rscript tests/testthat.R
```

The suite checks sequence preparation, model scoring, non-default motif lengths, nucleotide row identities, mixture endpoints, metric calculations, and a synthetic run of scripts 04–07 in fresh R processes. The synthetic run uses an alternate `CTCF_CONFIG`, temporary training data and outputs, and no final test set. It checks repeated evaluation determinism and confirms committed comparison files remain unchanged. This verifies execution and integration, not the published numerical results on real genomic inputs.

For real-data reproduction, first supply a verified GRCh38 FASTA and run scripts 01–03 following the configured provenance requirements. The genome is not bundled and the smoke test does not download it. Then run:

```sh
Rscript scripts/04_train_pwm.R
Rscript scripts/05_train_dinucleotide_markov.R
Rscript scripts/06_compare_pwm_dinucmarkov.R
Rscript scripts/07_combined_evaluation.R
```

Set `CTCF_CONFIG` to a copied configuration with separate `paths.models` and `paths.comparison` values for a review run. Scripts 06 and 07 write filenames that otherwise overwrite the committed comparison results. Both scripts use `cfg$seed`; each sample size is the number of positives sampled before cross-validation, while `n_training` records the positives actually used in each fold. Choose lambda using training cross-validation, then freeze it before final testing.

The current Markov estimator uses symmetric additive smoothing. The configured `shrinkage_kappa` grid is not implemented as a JASPAR-centered Bayesian prior in this branch; its empirical Markov results should not be described as that model. Full real-data replication also needs the original prepared sequences/splits, their input checksums and R/package versions. Those inputs are not committed, so the existing result tables alone cannot establish numerical reproducibility.

## optional fast comparison

```sh
Rscript scripts/08_compare_models_fast.R
```

Scripts 06 and 07 now use the fast implementation directly, writing their original CSV filenames under `paths.comparison`. On this checks branch only, script 08 runs both comparison families together and writes six tables under `paths.comparison/fast`. All paths retain the configured sample sizes, repetitions, folds, pseudocounts, seed formula, lambda interpretation and PRROC calculation.

The fast runner aligns training positives once against the fixed external reference, fits the two component models once per fold, and encodes/scans windows in bounded batches controlled by `evaluation.batch`. It reuses candidate-level component scores for all mixture weights, combining probabilities before taking the best window/strand. It does not learn alignments from validation labels or fit fold models using validation instances. No final test file is read.

Changing the batch size changes peak memory use and throughput without changing the statistical experiment. Avoid changing repetitions, folds or the lambda grid when reproducing the committed tables. The seeded sampler also depends on character sorting: the verified laptop run uses `LC_COLLATE=English_Canada.utf8`. The runtime patch writes only the original result tables. Regression tests, this document, the optional joint runner and the following audit commands are kept on this checks branch rather than merged into `model-development`:

```sh
Rscript tests/testthat.R
Rscript checks/verify_outputs.R path/to/recomputed/results results/comparison
Rscript checks/audit_splits.R
```

Use an alternate `CTCF_CONFIG` for isolated input/output paths. The split audit reads final-test sequences only for overlap/duplicate integrity checks; it does not fit models, compute test performance or select parameters.

## leakage boundaries

`fit_fast_models()` receives only fold-training rows and selects cached instances by those training-positive identifiers. The cache is produced by a pointwise transformation with the fixed external reference; it estimates no population parameters. Counterfactual tests replace validation sequences, labels and cached validation alignments and confirm that fitted parameters stay identical. Changing training sequences changes fitted parameters.

Before fitting a fold, the runner rejects shared sequence IDs, matched-pair IDs, overlap groups and identical or reverse-complement full windows across its training/validation boundary. It also rejects final-test rows during fitting and verifies the reference checksum against the prespecified configuration. The integration test supplies an unreadable `test.rds` sentinel; all training/CV scripts succeed without accessing it.

The real-data audit of all 100 sampled repetitions and 500 folds found no boundary crossings. There is one duplicated pair of negative 101-base windows in different training overlap groups (`negative_chr20_27322694` and `negative_chr20_27729219`); they did not cross folds in these runs. A future seed that splits them now causes an error rather than silently reusing the same sequence across a fold boundary. Repair such a dataset by grouping duplicate windows together with their matched pairs before resampling, and treat the resulting memberships as a new experiment.

The separate integrity audit found no shared chromosomes, sequence IDs or identical/reverse-complement full windows between training and final test. That audit reads final-test sequences only to check split integrity; the fast training/CV runner does not read them or score them. Audit checks do not select a motif, lambda or threshold.

The result tables summarize training cross-validation. Selecting lambda from these folds is valid tuning, but the selected maximum CV score is not an independent final-test estimate. Freeze the selected settings and refit before a separate final evaluation. The fast runner performs no automatic best-lambda selection and does not implement the JASPAR-centered Bayesian shrinkage model.
