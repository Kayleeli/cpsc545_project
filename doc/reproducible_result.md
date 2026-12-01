# Reproduce the two CTCF experiments

Run commands from the repository root in Git Bash or PowerShell. Use R 4.5.0 and the versions recorded in renv.lock.

~~~sh
Rscript -e 'renv::restore(prompt = FALSE)'
Rscript tests/testthat.R
~~~

## View or rebuild the main figure

- Open results/final_results/figures/main/model_performance.pdf and results/final_results/tables/model_performance.csv for the saved study results.
- To reproduce the main tables and exports from saved metrics without fitting models, run:

~~~sh
Rscript scripts/run_analysis.R report_rebuild saved
~~~

## Run both experiments

- **Prepared inputs.** In a fresh checkout, extract the bundled archive from the repository root. It contains the reference motif, ENCODE metadata, windows, matched controls and chromosome partitions. Then run stages 04–16.

~~~sh
Rscript -e 'unzip("data/prepared_data.zip", overwrite = FALSE)'
Rscript scripts/run_analysis.R prepared_replay prepared
~~~

- **Original inputs.** In a fresh checkout, run stages 01–16. This route downloads the pinned reference genome and ENCODE inputs. Allow at least 8 GB of free space.

~~~sh
Rscript scripts/run_analysis.R raw_replay raw
~~~

- Use a fresh run name each time. Outputs and per-stage logs go under results/runs/<run-name>/. The named-run command refuses to overwrite an existing run.
- The genome download, window preparation, repeated model fitting and reserved-window scoring are the expensive parts. The saved-results route skips them.
- The training environment needs the recorded English_Canada.utf8 collation for reproducible group ordering. The script stops if it is unavailable.

## Execution order

| Stages | Inputs and outputs |
| --- | --- |
| 01–03 | Acquire ENCODE ENCFF843VHC, GRCh38 and JASPAR MA0139.1. Prepare matched windows, split chromosomes and audit the boundary. |
| 04–05 | Align training positives and fit standalone empirical models. Stage 05 uses the alignments from 04. |
| 06–08 | Run low-data grouped CV for the empirical models, mixture and Bayesian models. Check endpoint agreement across the three tables. |
| 09–10 | Fit the standalone Bayesian diagnostics, then select each draw's parameters from saved CV, refit that draw and freeze its five models. |
| 11–12 | Tune independently on all training pairs. Link duplicate-containing groups, select settings, refit and freeze the full-data models. |
| 13 | Score the same reserved windows using each experiment's frozen models. |
| 14 | Audit predictions and partitions, compute the fixed JASPAR reference and exploratory chromosome checks. |
| 15–16 | Generate comparison tables and figures. Panels a/c show the low-data curves. Panels b/d show the five full-data fits. |

The reference tables and main figure use verified existing study outputs. The original full-data fit used tuning from 1,000 positives. Its results are preserved for provenance.

To regenerate the shared figure collection from the reference results, run `Rscript scripts/16_plot_results.R` from the repository root with the default environment. It writes directly to `results/final_results/figures/`. A named run writes the same four subfolders inside its own `final_results/figures/` directory.

## Exploratory overfitting check

- Compare dinucleotide and Bayesian dinucleotide at 50, 100, 250, 500, and 1,000 positive training examples. Each size uses 20 matched draws and the same five validation panels from the training chromosomes. The prior is tuned inside each draw.
- The mean AUPRC gap reduction was 0.0413 at 50 positives and 0.0002 at 1,000. The validation AUPRC gain fell from 0.0254 to approximately zero. See the [saved results](../results/diagnostics/overfitting).
- After preparing the inputs, run this from the repository root. The optional last argument sets the number of workers. The final test set stays outside this check.

~~~sh
Rscript scripts/check_overfitting.R results/runs/overfitting_replay 4
~~~

## Saved result record

- Low-data outputs reuse 500 fits from commit `1dd7cd5`. Myla’s original full-data results are from `5959259`.
- Full-data retuning used training-only CV after the original evaluation. A replay reproduced all 89,410 scores on the shared holdout.
