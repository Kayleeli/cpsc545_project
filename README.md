# CTCF binding-site prediction under limited and full training data

Five motif models rank 101-bp ENCODE K562 CTCF peak windows against length- and GC-matched genomic controls. The low-data experiment uses 50, 100, 250, 500 and 1,000 training positives with 20 draws per size. The full-data experiment uses all 35,763 training positives with one grouped five-fold tuning run.

## Main results

[Browse all figures](results/final_results/figures), including the combined main figure, training CV, low-data detail and exploratory chromosome checks.

- [Combined performance figure](results/final_results/figures/main/model_performance.pdf) and [caption](results/final_results/figures/main/caption.txt)
- [Final table for both experiments](results/final_results/tables/model_performance.csv)
- [Full-data settings and test scores before and after retuning](results/final_results/tables/full_data_original_vs_retuned.csv)
- [Workflow diagram](doc/workflow_dag.md), [reproduction commands](doc/reproducible_result.md) and [repository map](doc/repository_structure.md)

Bayesian shrinkage raised dinucleotide AUPRC by 0.02350 with 50 training positives and by 0.000073 at full size. The Bayesian PWM had the highest mean AUPRC at 50 and 100 positives. The probability mixture had the highest observed full-data AUPRC (0.95646) and AUROC (0.94641).

## Study design

Both experiments use fixed JASPAR MA0139.1 alignment, the same five model definitions and the same reserved test chromosomes. The full-data analysis retunes the mixture weight and Bayesian prior concentrations using training-fold AUPRC. Groups sharing an identical or reverse-complement sequence stay together during full-data CV. The low-data results retain their original validated folds.

Test performance describes peak-window discrimination in one K562 experiment. The full-data retuning was added after earlier test results had been seen. It extends the analysis on the same holdout and provides no independent validation. Across-draw intervals describe variation in training draws conditional on that holdout.
[Training and tuning figures 1–3, with captions](results/final_results/figures/training_cv)
