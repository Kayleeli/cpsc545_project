# 95% t intervals use training repetitions (df = repetitions - 1); chromosome effects use paired bootstrap intervals
library(ggplot2)
library(patchwork)
library(ragg)
library(scales)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(jsonlite)
library(tools)
for (name in c(
  "data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation", "bayesian_models", "bayesian_cv",
  "model_selection", "final_evaluation"
)) {
  source(file.path("R", paste0(name, ".R")))
}

source("R/report.R")
source("R/validation.R")

experiment <- Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation")
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
frozen <- load_recorded_experiment(cfg, experiment)
test <- readRDS(file.path(cfg$paths$splits, "test.rds"))
train <- readRDS(file.path(cfg$paths$splits, "train.rds"))
partition <- validate_final_partition(train, test, cfg)
evaluation <- file.path(experiment, "test_evaluation")
manifest <- fromJSON(file.path(evaluation, "test_manifest.json"))
if (unname(md5sum(file.path(cfg$paths$splits, "test.rds"))) != manifest$test_md5) {
  stop("test hash changed")
}
catalog <- read_report_catalog(experiment, manifest)
saved <- read.csv(file.path(evaluation, "test_metrics.csv"))

chromosome_metrics <- audit_cached_scores(experiment, frozen, test, catalog, saved)
effects <- summarize_chromosome_effects(chromosome_metrics)
intervals <- bootstrap_chromosome_effects(effects$differences, sort(unique(test$chromosome)))
references <- audit_reference_models(test, cfg)
quality <- audit_preprocessing(train, test, cfg)
prior_path <- references$prior_path

output <- file.path(experiment, "validation_checks")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
tables <- list(
  chromosome_metrics = chromosome_metrics, chromosome_means = effects$means,
  chromosome_pwm_differences = effects$differences, exploratory_intervals = intervals,
  fixed_jaspar_reference = references$reference, constant_reference = references$chance,
  peak_filter_counts = quality$peak_counts,
  preprocessing_qc = quality$qc, partition = partition
)
for (name in names(tables)) {
  write.csv(tables[[name]], file.path(output, paste0(name, ".csv")),
    row.names = FALSE
  )
}
intervals <- tables$exploratory_intervals

for (size in sort(unique(intervals$sample_size))) {
  save_report_figure(output, paste0("chromosome_effects_", size),
    function() plot_chromosome_effects(intervals, size),
    width = 10, height = 4, formats = c("png", "pdf", "svg")
  )
}

capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
files <- list.files(output, pattern = "\\.(csv|txt|png|pdf|svg)$", full.names = TRUE)
provenance <- list(
  stage = "post_hoc_validation_checks", seed = 20261129, bootstrap_draws = 2000,
  interval_estimand = "equal-chromosome mean metric difference averaged over fixed training repetitions",
  uncertainty = "exploratory percentile intervals conditional on frozen fits; six chromosomes; not multiplicity adjusted",
  models_refitted = FALSE, cached_evaluations_verified = nrow(saved), fixed_prior_rescored = TRUE,
  inputs = as.list(setNames(
    unname(md5sum(c(
      file.path(cfg$paths$splits, "train.rds"),
      file.path(cfg$paths$splits, "test.rds"), prior_path, file.path(
        experiment,
        "frozen_manifest.rds"
      )
    ))),
    c("train", "test", "prior", "frozen_manifest")
  )),
  source = as.list(md5sum(c(
    "scripts/14_validate_predictions.R",
    "R/report.R", "R/validation.R"
  ))),
  outputs = as.list(setNames(unname(md5sum(files)), basename(files)))
)
write_json(provenance, file.path(output, "audit_manifest.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

run <- Sys.getenv("CTCF_RUN_DIR")
for (dir in c("preprocessing", "comparisons")) dir.create(file.path(run, dir), recursive = TRUE, showWarnings = FALSE)
for (f in c("partition.csv", "preprocessing_qc.csv", "peak_filter_counts.csv")) {
  stopifnot(file.copy(file.path(output, f), file.path(run, "preprocessing", f)))
}
stopifnot(file.copy(file.path(output, "fixed_jaspar_reference.csv"), file.path(run, "comparisons")))
source("R/check_full_predictions.R", local = new.env())
