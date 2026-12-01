# Repository structure

- data/ contains pinned input metadata and the prepared-data archive. Raw, reference, processed and split files are generated or extracted locally.
- config/ and renv.lock define the common analysis settings and R dependencies.
- R/ contains the shared model, CV, scoring, audit and plotting code. R/frozen_source/ preserves historical source records.
- scripts/01–16 are ordered analysis entry points. scripts/run_analysis.R creates a fresh named run and executes the stages. scripts/render_workflow.R renders the documentation diagram.
- results/final_results/ is the publication collection for both experiments. figures/ contains main/, training_cv/, low_data/ and chromosome_checks/. tables/ contains the shared performance table, per-draw low-data results, full-data fits and the original-versus-retuned comparison.
- results/runs/reference/ contains the verified analysis inputs, intermediate results and provenance for rebuilding the publication collection. Each new run uses its own sibling folder.
  - preprocessing/ contains split and sequence QC.
  - cv/low_data/ and cv/full_data/ contain training-only fold metrics and settings. The draw-specific low-data freeze also keeps a verified CV snapshot and its selections in low_data/.
  - low_data/ and full_data/ contain the experiment-specific metrics. Fresh runs also generate model bundles and predictions.
  - comparisons/ contains the historical full-data comparison and fixed motif baseline.
  - provenance/ contains source and run records. Fresh runs also retain diagnostic_models/ and detailed low_data/validation_checks outputs for inspection.
- results/history/full_training_original/ preserves Myla's original full-training figure, scores and metrics. results/comparison/ and results/final_evaluation/ preserve the original low-data outputs and manifests.
- tests/ contains the project's input and data-processing checks.
