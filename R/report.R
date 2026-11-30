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
  variants <- unname(md5sum(path))
  for (ending in c("\n", "\r\n")) {
    writeBin(charToRaw(paste0(paste(lines, collapse = ending), ending)), temporary)
    variants <- c(variants, unname(md5sum(temporary)))
  }
  if (!expected %in% variants) {
    stop("saved experiment input changed: ", path)
  }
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

save_report_figure <- function(directory, name, draw, width = 11, height = 6,
  formats = c("png", "pdf")) {
  for (extension in formats) {
    path <- file.path(directory, paste0(name, ".", extension))
    if (extension == "png") png(path, width = width, height = height, units = "in", res = 300)
    if (extension == "pdf") pdf(path, width = width, height = height, family = "Helvetica",
      useDingbats = FALSE)
    if (extension == "svg") svg(path, width = width, height = height)
    draw()
    dev.off()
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
      main = if (paired) paste(metric, "difference from PWM") else paste(metric,
        "across training sizes"))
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
          !setequal(rows$repetition,
            seq_len(protocol$repetitions)) || any(!rows$parameter %in% grid)) {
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
    image(seq_along(values), seq_along(sizes), counts, col = palette, zlim = c(0,
      protocol$repetitions),
      xaxt = "n", yaxt = "n",
        xlab = if (model == "Combined") "lambda (PWM weight)" else "kappa (JASPAR prior strength)",
      ylab = "Training positives", main = paste(model_labels[model], "- CV selection counts"))
    axis(1, at = seq_along(values), labels = values, cex.axis = .85)
    axis(2, at = seq_along(sizes), labels = sizes, cex.axis = .85)
    for (i in seq_along(values)) for (j in seq_along(sizes)) {
      if (counts[i, j] > 0) text(i, j, counts[i, j], cex = .85,
        col = if (counts[i, j] > protocol$repetitions * .55) "white" else "#243746")
    }
  }
}

report_metric_table <- function(summary, metric) {
  sizes <- sort(unique(summary$sample_size))
  lines <- c(paste0("| Model | ", paste(sizes, collapse = " | "), " |"),
    paste0("| --- | ", paste(rep("---:", length(sizes)), collapse = " | "), " |"))
  for (model in names(model_labels)) {
    rows <- summary[summary$model == model, ]
    rows <- rows[match(sizes, rows$sample_size), ]
    values <- sprintf("%.4f (+/- %.4f)", rows[[paste0("mean_", metric)]], rows[[paste0("sd_",
      metric)]])
    lines <- c(lines, paste0("| ", model_labels[model], " | ", paste(values, collapse = " | "),
      " |"))
  }
  lines
}

# recover file names omitted by older json manifests
read_report_catalog <- function(experiment, test_record) {
  catalog_path <- file.path(experiment, "artifact_hashes.csv")
  if (file.exists(catalog_path)) {
    catalog <- read.csv(catalog_path)
  } else {
    # older manifests store test hashes in generation order rather than with file names
    frozen_path <- file.path(experiment, "frozen_manifest.rds")
    if (unname(md5sum(frozen_path)) != test_record$frozen_manifest_md5) {
      stop("freeze record changed")
    }
    frozen <- readRDS(frozen_path)
    paths <- c("test_metrics.csv", "test_summary.csv", "partition_audit.csv",
      paste0("scores/", basename(frozen$model_files)))
    hashes <- unlist(test_record$artifacts, use.names = FALSE)
    if (length(paths) != length(hashes)) {
      stop("unrecognized test artifact layout")
    }
    catalog <- rbind(data.frame(root = "experiment", path = names(frozen$artifacts),
      md5 = unname(frozen$artifacts)), data.frame(root = "test_evaluation", path = paths,
        md5 = hashes))
  }
  catalog
}
