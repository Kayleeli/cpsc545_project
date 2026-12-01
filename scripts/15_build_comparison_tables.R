library(jsonlite)
library(tools)
source("R/report.R")

experiment <- Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation")
started <- proc.time()[["elapsed"]]
protocol <- fromJSON(file.path(experiment, "protocol.json"))$protocol
test_record <- fromJSON(file.path(experiment, "test_evaluation/test_manifest.json"))
if (test_record$stage != "reserved_test_evaluation_complete") {
  stop("complete step four before reporting")
}
inputs <- c("test_evaluation/test_metrics.csv", "test_evaluation/test_summary.csv",
  "test_evaluation/partition_audit.csv", "selected_parameters.csv", "protocol.json")
catalog_path <- file.path(experiment, "artifact_hashes.csv")
catalog <- read_report_catalog(experiment, test_record)
for (path in inputs) {
  local <- sub("^test_evaluation/", "", path)
  namespace <- if (startsWith(path, "test_evaluation/")) "test_evaluation" else "experiment"
  expected <- catalog$md5[catalog$root == namespace & catalog$path == local]
  if (length(expected) != 1L) {
    stop("missing recorded hash for ", path)
  }
  verify_report_input(file.path(experiment, path), expected)
}
if (!file.exists(catalog_path)) write.csv(catalog, catalog_path, row.names = FALSE)

metrics <- read.csv(file.path(experiment, inputs[1]))
saved_summary <- read.csv(file.path(experiment, inputs[2]))
selected <- read.csv(file.path(experiment, "selected_parameters.csv"))
validate_report_metrics(metrics, protocol)
summary <- summarize_report_values(metrics, c("AUPRC", "AUROC"))
if (!isTRUE(all.equal(summary, saved_summary, tolerance = 1e-12, check.attributes = FALSE))) {
  stop("the saved summary disagrees with the per-repetition metrics")
}

paired <- paired_pwm_differences(metrics)
gains <- summarize_report_values(paired, c("delta_AUPRC", "delta_AUROC"))
frequency <- selection_frequency(selected, protocol)

output <- file.path(experiment, "report")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write.csv(summary, file.path(output, "model_comparison.csv"), row.names = FALSE)
write.csv(paired, file.path(output, "paired_pwm_differences.csv"), row.names = FALSE)
write.csv(gains, file.path(output, "paired_pwm_summary.csv"), row.names = FALSE)
write.csv(frequency, file.path(output, "cv_selection_frequency.csv"), row.names = FALSE)

save_report_figure(output, "test_learning_curves", function() plot_report_comparison(summary))
save_report_figure(output, "paired_pwm_gains", function() plot_report_comparison(gains,
  paired = TRUE))
save_report_figure(output, "cv_selection_frequency",
  function() plot_selection_frequency(frequency, protocol), height = 9)

tables <- c("# Final model comparison", "", paste("Values are mean (+/- SD) over",
  protocol$repetitions, "training subsamples."),
  "The same reserved test set is reused; these SDs are not confidence intervals.", "",
    "## Test AUPRC", "",
  report_metric_table(summary, "AUPRC"), "", "## Test AUROC", "", report_metric_table(summary,
    "AUROC"))
writeLines(tables, file.path(output, "comparison_tables.md"))

artifacts <- sort(list.files(output, full.names = TRUE))
artifacts <- artifacts[basename(artifacts) != "report_manifest.json"]
source <- c("scripts/15_build_comparison_tables.R", "R/report.R")
record <- list(stage = "step_five_report_generated", inputs = as.list(setNames(
  unname(md5sum(file.path(experiment, inputs))), inputs)),
  source = as.list(setNames(unname(md5sum(source)), source)),
  outputs = as.list(setNames(unname(md5sum(artifacts)), basename(artifacts))),
  model_changes = FALSE, new_test_scoring = FALSE, palette = "Triglav",
  model_colors = as.list(model_colors), error_bars = "one sd across training subsamples",
  elapsed_seconds = proc.time()[["elapsed"]] - started)
write_json(record, file.path(output, "report_manifest.json"), pretty = TRUE,
  auto_unbox = TRUE)

source("R/integrated_tables.R", local = new.env())
