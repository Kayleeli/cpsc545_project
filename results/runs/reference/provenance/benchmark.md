# Full-training benchmark

This is a post-hoc harmonization on the existing K562 holdout. The historical test results were already known. All parameter selection for the revised benchmark uses the training partition.

## Reproduce

- Start at the repository root with the original project dependencies and the prepared reference-analysis inputs in data/splits and data/reference. The input hashes are in partition_check.txt and run_info.txt.
- Run Rscript scripts/check_full_training_inputs.R to audit the train/test split. Run Rscript scripts/check_full_training_folds.R to reproduce the diagnostic for the historical grouping rule.
- Run Rscript scripts/11_test_evaluation.R, then Rscript scripts/12_full_training_report.R. The outputs go to results/full_training_retuned. The historical full-data and repeated-subsampling outputs stay separate.

## Design

- The historical fit used the best average CV settings at 1,000 positives. The revised fit uses one grouped five-fold CV over 35,763 training pairs. Subsampling the entire population repeatedly would add no information about training-sample variability.
- The upstream sequence preparation and chromosome splitting scripts differ only in final newline between the two source commits. The benchmark reads the reference branch's prepared partitions. The historical Bayesian models record a different training-file MD5. Their ordered positive IDs and the empirical model parameters agree with the reference inputs. Historical negative rows and all coordinate fields cannot be independently verified without that original training file.
- Alignment scans each positive independently against fixed MA0139.1. Caching these alignments uses no estimated quantities from the validation folds. Fold-specific counts and motif probabilities use the fitting folds only.
- Duplicate sequences, including reverse complements, link entire genomic groups before applying the original balanced fold assignment. The observed cross-fold collision involved two negative windows on chromosome 20. The upstream partitions are unchanged. All five models use identical folds.
- CV uses the reference collation and seed formula with repetition 1. Mean fold AUPRC selects the smallest parameter within 1e-12 of the best. The grids come directly from the configuration. PWM and dinucleotide have fixed pseudocounts and no tuned parameter.
- The empirical mixture is represented by its two component models and selected lambda. Both empirical components are independent of tuning and are fitted once for the final result. The Bayesian models are refitted after CV. Final predictions use both strands.
- The full-data benchmark has one fit per model. Reported differences are descriptive and the previous use of the same test set precludes independent confirmation. The 20 repetitions at each smaller size reflect different training samples evaluated on that same holdout.

## Findings

The mixture led on both metrics after retuning (AUPRC 0.956459, AUROC 0.946411). Its AUPRC increased by 0.000269 from the historical full-training fit. The selected mixture weight changed from 0.75 to 0.50, Bayesian PWM concentration from 100 to 1,000, and Bayesian dinucleotide concentration from 20 to 100. The Bayesian PWM choice is at the upper end of the prespecified grid.

The Bayesian dinucleotide AUPRC gain over empirical dinucleotide was 0.02350, 0.01092, 0.00293, 0.00133 and 0.00051 at 50, 100, 250, 500 and 1,000 positives. With 35,763 positives it was 0.000073. Bayesian PWM had the highest mean AUPRC at 50 and 100 positives and was effectively tied with empirical PWM at full size. These are observed differences on one shared K562 test cohort.

All 155 fold metrics were saved. All ten final metrics from each full-data analysis were recomputed from the corresponding predictions and test labels to within 1e-12. The two originally conflicting rows are now in fold 5. All folds contain equal positive and negative counts. Startup locale and package build-version warnings were logged under R 4.5.0; the CV collation was set explicitly and is recorded in run_info.txt.

## Files for review

The tracked change is scripts/11_test_evaluation.R (55 additions and 9 deletions relative to 5959259). R/figure_theme.R is the reference plotting theme. scripts/12_full_training_report.R verifies predictions, builds the comparison tables and exports the figure. scripts/check_full_training_inputs.R audits the partitions; scripts/check_full_training_folds.R documents the failure under the original grouping procedure. The preliminary run.log records that failed attempt; retuned.log and report.log are from the successful run. The data/splits RDS inputs and data/reference motif are local input copies. See the results alongside this file for the selected parameters, individual predictions, fitted components, seed, fold membership and figure exports.
