args <- commandArgs(TRUE)
if (length(args) != 2L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", args[1]) ||
    !args[2] %in% c("prepared", "raw", "saved")) {
  stop("usage: Rscript scripts/run_analysis.R <new-run-name> <prepared|raw|saved>")
}
run <- file.path("results/runs", args[1])
if (dir.exists(run)) stop("choose a new run name to preserve the existing outputs")
dir.create(file.path(run, "provenance"), recursive = TRUE)
Sys.setenv(CTCF_RUN_DIR = run, CTCF_FINAL_DIR = file.path(run, "low_data"))
if (args[2] == "saved") {
  ref <- "results/runs/reference"
  files <- c("low_data/test_evaluation/test_metrics.csv", "full_data/final_test_metrics.csv",
    "cv/low_data/combined_summary.csv", "cv/low_data/bayesian_summary.csv", "cv/full_data/fold_assignments.csv", "comparisons/fixed_jaspar_reference.csv", "comparisons/full_training_comparison.csv")
  for (f in files) {
    dir.create(dirname(file.path(run, f)), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(file.path(ref, f), file.path(run, f)))
  }
  source("R/integrated_tables.R", local = new.env())
  Sys.setenv(CTCF_FINAL_DIR = "results/final_evaluation")
  source("scripts/16_plot_results.R", local = new.env())
} else {
  cfg <- yaml::read_yaml(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
  cfg$paths$models <- file.path(run, "diagnostic_models")
  cfg$paths$comparison <- file.path(run, "cv/low_data")
  cfg$paths$evaluation <- file.path(run, "low_data_diagnostics")
  cfg$paths$figures <- file.path(run, "figures/exploratory")
  cfg$paths$tables <- file.path(run, "tables")
  config <- file.path(run, "provenance/config.yaml")
  yaml::write_yaml(cfg, config)
  Sys.setenv(CTCF_CONFIG = config, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  steps <- sort(list.files("scripts", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE))
  if (args[2] == "prepared") steps <- steps[-(1:3)]
  for (path in steps) {
    flags <- if (startsWith(basename(path), "01_")) "--download-genome" else character()
    log <- file.path(run, "provenance", paste0(basename(path), ".log"))
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", path, flags), stdout = log, stderr = log)
    if (status != 0) stop("failed at ", path, "; see ", log)
  }
}
