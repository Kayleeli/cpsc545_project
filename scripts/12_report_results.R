# build step five from saved metrics without fitting or scoring any model
model_labels <- c(PWM = "PWM", Markov = "Dinucleotide", Combined = "Mixture",
  BayesianPWM = "Bayesian PWM", BayesianDinucleotide = "Bayesian dinucleotide")
model_colors <- c(PWM = "#213958", Markov = "#386EC2", Combined = "#990006",
  BayesianPWM = "#B9741F", BayesianDinucleotide = "#625D0A")
model_points <- setNames(c(16, 17, 15, 18, 8), names(model_labels))
model_lines <- setNames(c(1, 2, 1, 3, 4), names(model_labels))

# accept only the recorded bytes or a change in text line endings
verify_report_input <- function(path, expected) {
  temporary <- tempfile()
  on.exit(unlink(temporary))
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  variants <- unname(tools::md5sum(path))
  for (ending in c("\n", "\r\n")) {
    writeBin(charToRaw(paste0(paste(lines, collapse = ending), ending)), temporary)
    variants <- c(variants, unname(tools::md5sum(temporary)))
  }
  if (!expected %in% variants) stop("saved experiment input changed: ", path)
  invisible(TRUE)
}

# validate complete model-by-size-by-repetition coverage before summarizing
validate_report_metrics <- function(metrics, protocol) {
  expected <- expand.grid(sample_size = protocol$sizes, repetition = seq_len(protocol$repetitions),
    model = names(model_labels), stringsAsFactors = FALSE)
  key <- function(data) paste(data$sample_size, data$repetition, data$model, sep = ":")
  if (nrow(metrics) != nrow(expected) || anyDuplicated(key(metrics)) ||
      !setequal(key(metrics), key(expected)) || anyNA(metrics[c("AUPRC", "AUROC", "n_test")]) ||
      any(!is.finite(metrics$AUPRC) | !is.finite(metrics$AUROC)) ||
      any(metrics$AUPRC < 0 | metrics$AUPRC > 1 | metrics$AUROC < 0 | metrics$AUROC > 1) ||
      length(unique(metrics$n_test)) != 1L) stop("incomplete or invalid saved test metrics")
  invisible(TRUE)
}

# pair each alternative with the pwm trained on the same subsample
paired_pwm_differences <- function(metrics) {
  baseline <- metrics[metrics$model == "PWM", c("sample_size", "repetition", "AUPRC", "AUROC")]
  names(baseline)[3:4] <- c("pwm_AUPRC", "pwm_AUROC")
  paired <- merge(metrics[metrics$model != "PWM", ], baseline, by = c("sample_size", "repetition"))
  data.frame(paired[c("sample_size", "repetition", "model")],
    delta_AUPRC = paired$AUPRC - paired$pwm_AUPRC,
    delta_AUROC = paired$AUROC - paired$pwm_AUROC)
}

# summarize subsample variation without treating the shared test set as independent replicates
summarize_report_values <- function(data, columns) {
  records <- list()
  index <- 0L
  for (size in sort(unique(data$sample_size))) {
    for (model in names(model_labels)) {
      rows <- data[data$sample_size == size & data$model == model, ]
      if (!nrow(rows)) next
      index <- index + 1L
      record <- data.frame(sample_size = size, model = model, repetitions = nrow(rows))
      for (column in columns) {
        record[[paste0("mean_", column)]] <- mean(rows[[column]])
        record[[paste0("sd_", column)]] <- sd(rows[[column]])
      }
      records[[index]] <- record
    }
  }
  do.call(rbind, records)
}

# write matching raster and vector figures with the same layout
save_report_figure <- function(directory, name, draw, width = 11, height = 6) {
  for (extension in c("png", "pdf")) {
    path <- file.path(directory, paste0(name, ".", extension))
    if (extension == "png") png(path, width = width, height = height, units = "in", res = 300)
    if (extension == "pdf") pdf(path, width = width, height = height, family = "Helvetica", useDingbats = FALSE)
    tryCatch(draw(), finally = dev.off())
  }
}

# show means and one sd across the prespecified training repetitions
plot_report_comparison <- function(summary, paired = FALSE) {
  sizes <- sort(unique(summary$sample_size))
  models <- names(model_labels)
  if (paired) models <- setdiff(models, "PWM")
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, .21))
  par(family = "sans", mar = c(4.2, 4.6, 2.4, 1.2), mgp = c(2.8, .7, 0), las = 1)
  for (metric in c("AUPRC", "AUROC")) {
    column <- if (paired) paste0("delta_", metric) else metric
    means <- summary[[paste0("mean_", column)]]
    sds <- summary[[paste0("sd_", column)]]
    limits <- range(means - sds, means + sds, if (paired) 0 else numeric())
    padding <- max(diff(limits) * .12, .0005)
    limits <- limits + c(-padding, padding)
    if (!paired) limits <- pmax(0, pmin(1, limits))
    plot(range(sizes), limits, type = "n", log = "x", xaxt = "n", bty = "n",
      xlab = "Training positives",
      ylab = if (paired) paste("Difference in", metric) else paste("Test", metric),
      main = if (paired) paste(metric, "difference from PWM") else paste(metric, "across training sizes"))
    abline(h = axTicks(2), col = "#E8EDF1", lwd = .8)
    axis(1, at = sizes, labels = format(sizes, big.mark = ",", trim = TRUE))
    if (paired) abline(h = 0, col = "#7B8794", lty = 2)
    for (model in models) {
      rows <- summary[summary$model == model, ]
      rows <- rows[order(rows$sample_size), ]
      mean <- rows[[paste0("mean_", column)]]
      sd <- rows[[paste0("sd_", column)]]
      arrows(rows$sample_size, mean - sd, rows$sample_size, mean + sd,
        angle = 90, code = 3, length = .035, col = adjustcolor(model_colors[model], alpha.f = .5))
      lines(rows$sample_size, mean, col = model_colors[model], lwd = 2, lty = model_lines[model])
      points(rows$sample_size, mean, col = model_colors[model], pch = model_points[model], cex = .9)
    }
  }
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = model_labels[models], col = model_colors[models],
    pch = model_points[models], lty = model_lines[models], lwd = 2, ncol = 3, bty = "n", cex = .9)
  note <- paste("Mean +/- 1 SD across", unique(summary$repetitions),
    "training subsamples; shared reserved test set; metric axes are zoomed")
  text(.5, .06, note, cex = .78)
}

# count every cv choice, including parameter candidates that were never selected
selection_frequency <- function(selected, protocol) {
  if (nrow(selected) != length(protocol$sizes) * protocol$repetitions * 3L ||
      anyNA(selected[c("sample_size", "repetition", "model", "parameter")])) {
    stop("incomplete or invalid saved cv choices")
  }
  records <- list()
  index <- 0L
  for (model in c("Combined", "BayesianPWM", "BayesianDinucleotide")) {
    grid <- if (model == "Combined") protocol$lambda_grid else protocol$kappa_grid
    for (size in protocol$sizes) {
      rows <- selected[selected$model == model & selected$sample_size == size, ]
      if (nrow(rows) != protocol$repetitions || anyDuplicated(rows$repetition) ||
          !setequal(rows$repetition, seq_len(protocol$repetitions)) || any(!rows$parameter %in% grid)) {
        stop("incomplete or invalid saved cv choices")
      }
      for (value in grid) {
        index <- index + 1L
        count <- sum(rows$parameter == value)
        records[[index]] <- data.frame(sample_size = size, model = model, parameter = value,
          count = count, fraction = count / protocol$repetitions)
      }
    }
  }
  do.call(rbind, records)
}

# display the training-only parameter choices without selecting anything from test scores
plot_selection_frequency <- function(frequency, protocol) {
  par(mfrow = c(3, 1), family = "sans", mar = c(4.6, 5, 2.5, 1), mgp = c(2.6, .7, 0), las = 1)
  palette <- colorRampPalette(c("#FFFFFF", "#B5B5B2", "#213958"))(101)
  for (model in c("Combined", "BayesianPWM", "BayesianDinucleotide")) {
    rows <- frequency[frequency$model == model, ]
    values <- sort(unique(rows$parameter))
    sizes <- sort(unique(rows$sample_size))
    counts <- matrix(0, length(values), length(sizes))
    counts[cbind(match(rows$parameter, values), match(rows$sample_size, sizes))] <- rows$count
    image(seq_along(values), seq_along(sizes), counts, col = palette, zlim = c(0, protocol$repetitions),
      xaxt = "n", yaxt = "n", xlab = if (model == "Combined") "lambda (PWM weight)" else "kappa (JASPAR prior strength)",
      ylab = "Training positives", main = paste(model_labels[model], "- CV selection counts"))
    axis(1, at = seq_along(values), labels = values, cex.axis = .85)
    axis(2, at = seq_along(sizes), labels = sizes, cex.axis = .85)
    for (i in seq_along(values)) for (j in seq_along(sizes)) {
      if (counts[i, j] > 0) text(i, j, counts[i, j], cex = .85,
        col = if (counts[i, j] > protocol$repetitions * .55) "white" else "#243746")
    }
  }
}

# format tables for the report while keeping full numeric values in separate csv files
report_metric_table <- function(summary, metric) {
  sizes <- sort(unique(summary$sample_size))
  lines <- c(paste0("| Model | ", paste(sizes, collapse = " | "), " |"),
    paste0("| --- | ", paste(rep("---:", length(sizes)), collapse = " | "), " |"))
  for (model in names(model_labels)) {
    rows <- summary[summary$model == model, ]
    rows <- rows[match(sizes, rows$sample_size), ]
    values <- sprintf("%.4f (+/- %.4f)", rows[[paste0("mean_", metric)]], rows[[paste0("sd_", metric)]])
    lines <- c(lines, paste0("| ", model_labels[model], " | ", paste(values, collapse = " | "), " |"))
  }
  lines
}

# generate the final comparison artifacts from the completed evaluation records
run_results_report <- function(experiment = "results/final_evaluation") {
  started <- proc.time()[["elapsed"]]
  protocol <- jsonlite::fromJSON(file.path(experiment, "protocol.json"))$protocol
  test_record <- jsonlite::fromJSON(file.path(experiment, "test_evaluation/test_manifest.json"))
  if (test_record$stage != "reserved_test_evaluation_complete") stop("complete step four before reporting")
  inputs <- c("test_evaluation/test_metrics.csv", "test_evaluation/test_summary.csv",
    "test_evaluation/partition_audit.csv", "selected_parameters.csv", "protocol.json")
  catalog <- read.csv(file.path(experiment, "artifact_hashes.csv"))
  for (path in inputs) {
    local <- sub("^test_evaluation/", "", path)
    namespace <- if (startsWith(path, "test_evaluation/")) "test_evaluation" else "experiment"
    expected <- catalog$md5[catalog$root == namespace & catalog$path == local]
    if (length(expected) != 1L) stop("missing recorded hash for ", path)
    verify_report_input(file.path(experiment, path), expected)
  }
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
  save_report_figure(output, "paired_pwm_gains", function() plot_report_comparison(gains, paired = TRUE))
  save_report_figure(output, "cv_selection_frequency", function() plot_selection_frequency(frequency, protocol), height = 9)
  tables <- c("# Final model comparison", "", paste("Values are mean (+/- SD) over",
    protocol$repetitions, "training subsamples."),
    "The same reserved test set is reused; these SDs are not confidence intervals.", "", "## Test AUPRC", "",
    report_metric_table(summary, "AUPRC"), "", "## Test AUROC", "", report_metric_table(summary, "AUROC"))
  writeLines(tables, file.path(output, "comparison_tables.md"))
  artifacts <- sort(list.files(output, full.names = TRUE))
  artifacts <- artifacts[basename(artifacts) != "report_manifest.json"]
  source <- "scripts/12_report_results.R"
  record <- list(stage = "step_five_report_generated", inputs = as.list(setNames(
    unname(tools::md5sum(file.path(experiment, inputs))), inputs)),
    source = as.list(setNames(unname(tools::md5sum(source)), source)),
    outputs = as.list(setNames(unname(tools::md5sum(artifacts)), basename(artifacts))),
    model_changes = FALSE, new_test_scoring = FALSE, palette = "Triglav",
    model_colors = as.list(model_colors), error_bars = "one sd across training subsamples",
    elapsed_seconds = proc.time()[["elapsed"]] - started)
  jsonlite::write_json(record, file.path(output, "report_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
  message("saved step five figures and tables in ", output)
  invisible(list(summary = summary, gains = gains, frequency = frequency))
}

if (sys.nframe() == 0L) run_results_report(Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation"))
