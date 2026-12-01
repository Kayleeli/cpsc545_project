# keep axes and model markings consistent across the paper layouts
paper_panel <- function(summary, metric, models = names(model_labels), title = "",
  highlight = NULL) {
  sizes <- sort(unique(summary$sample_size))
  rows <- summary[summary$model %in% models, ]
  means <- rows[[paste0("mean_", metric)]]
  spreads <- rows[[paste0("sd_", metric)]]
  limits <- range(means - spreads, means + spreads)
  limits <- limits + c(-1, 1) * max(diff(limits) * .12, .001)
  plot(range(sizes), limits, type = "n", log = "x", xaxt = "n", bty = "n",
    xlab = "Training positives", ylab = paste("Test", metric), main = title)
  axis(1, at = sizes, labels = sizes)
  abline(h = axTicks(2), col = "#E8EDF1")
  if (!is.null(highlight)) models <- c(setdiff(models, highlight), highlight)
  for (model in models) {
    data <- rows[rows$model == model, ]
    data <- data[order(data$sample_size), ]
    center <- data[[paste0("mean_", metric)]]
    spread <- data[[paste0("sd_", metric)]]
    color <- if (is.null(highlight) || model == highlight) model_colors[model] else "#D5D9DD"
    arrows(data$sample_size, center - spread, data$sample_size, center + spread,
      angle = 90, code = 3, length = .025, col = adjustcolor(color, .45))
    lines(data$sample_size, center, col = color, lty = model_lines[model], lwd = 1.8)
    points(data$sample_size, center, col = color, pch = model_points[model], cex = .8)
  }
}

# use one shared legend instead of repeating labels inside every panel
paper_legend <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = model_labels, col = model_colors, pch = model_points,
    lty = model_lines, lwd = 1.8, ncol = 3, bty = "n", cex = .85)
}

plot_paper_overview <- function(summary) {
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, .2))
  par(family = "sans", mar = c(3.6, 4.1, 1.8, .7), mgp = c(2.5, .6, 0), las = 1)
  paper_panel(summary, "AUPRC", title = "A  Test AUPRC")
  paper_panel(summary, "AUROC", title = "B  Test AUROC")
  paper_legend()
}

# separate the five models into panels with identical axes for easier reading
plot_paper_small_multiples <- function(summary) {
  par(mfrow = c(2, 3), family = "sans", mar = c(3.5, 4, 2, .6),
    mgp = c(2.5, .6, 0), las = 1, cex = .85)
  for (model in names(model_labels)) {
    paper_panel(summary, "AUPRC", title = model_labels[model], highlight = model)
  }
  plot.new()
  text(.5, .6, "Test AUPRC across training sizes", cex = 1)
  text(.5, .4, "Same axes in all panels\nBars show one SD\nGray curves show the other models",
    cex = .9)
}

# show all training repetitions at a fixed size instead of hiding them behind a mean
plot_paper_repetitions <- function(metrics, size = max(metrics$sample_size)) {
  par(mfrow = c(1, 2), family = "sans", mar = c(4.8, 4.2, 2, .7),
    mgp = c(2.6, .6, 0), las = 1)
  models <- names(model_labels)
  for (metric in c("AUPRC", "AUROC")) {
    rows <- metrics[metrics$sample_size == size, ]
    plot(c(.6, 5.4), range(rows[[metric]]), type = "n", xaxt = "n", bty = "n",
      xlab = "", ylab = paste("Test", metric), main = paste(format(size, big.mark = ","),
        "training positives"))
    abline(h = axTicks(2), col = "#E8EDF1")
    for (i in seq_along(models)) {
      values <- rows[rows$model == models[i], ]
      values <- values[order(values$repetition), ]
      offset <- seq(-.15, .15, length.out = nrow(values))
      points(i + offset, values[[metric]], pch = model_points[i],
        col = adjustcolor(model_colors[i], .65), cex = .75)
      segments(i - .22, mean(values[[metric]]), i + .22, mean(values[[metric]]), lwd = 2.5)
    }
    axis(1, at = seq_along(models), labels = FALSE, tick = FALSE)
    mtext(c("PWM", "Dinucl.", "Mixture", "Bayes\nPWM", "Bayes\ndinucl."),
      side = 1, at = seq_along(models), line = 1.5, cex = .75)
  }
}
