# Study output provenance

- Low-data source: review/analysis-cleanup, 1dd7cd59aa50f65e87dba738c1a74488e9e6ffda. The low-data metrics, CV tables, checksums and model labels were retained from that analysis.
- Original full-data source: Myla's final_evaluation, 5959259ed6f1b4ed8fb696acafbcb1c232dbc1d7. The original Figure 4 and its metrics are in results/history/full_training_original/.
- Full-data retuning: the uncommitted analysis/full-training-retuned worktree based on Myla's commit. Its input checks, grouped CV results, selected parameters, saved fit components, predictions and metrics were imported. benchmark.md records that workflow as executed, including its historical script paths.
- The integrated figure and reader-facing table were generated from saved scores. Original artifacts and their manifests retain their original names and hashes. The original historical full-training input checksum discrepancy remains unresolved.
- The same saved holdout is used in both main experiments. The full-data retuning is post hoc. The fixed JASPAR scorer is an external reference. All five fitted models use the same fixed motif for alignment.

## Integration verification

- The named-run entry point completed stages 04–16 on a small fixture. All 26 repository tests passed under R 4.5.0.
- Stage 03 regenerated the real study split from the archived prepared windows. Train and test MD5s matched the recorded inputs.
- The production-size full-data replay reproduced all 71,526 fold assignments, all 155 fold-level metrics, all three selected parameters, every final AUROC and AUPRC, and every held-out score for all five models (89,410 scores).
- Rebuilding the main study table and PNG through the saved-results route produced byte-identical files. The authors' stored low-data study outputs were retained; a new production-size replay from raw downloads through all 500 low-data fits was not performed during integration.
