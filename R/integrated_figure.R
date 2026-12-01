library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)
source("R/figure_theme.R")
run <- Sys.getenv("CTCF_RUN_DIR", "results/runs/reference")
res <- read_csv(file.path(if (run == "results/runs/reference") "results" else run, "final_results/tables/model_performance.csv"), show_col_types = FALSE)
labels <- gsub("\n", " ", nms)
res$model <- factor(res$model, levels = labels, labels = names(nms))
ref <- read_csv(file.path(run, "comparisons/fixed_jaspar_reference.csv"), show_col_types = FALSE)
panels <- list()
for (metric_name in c("AUPRC", "AUROC")) {
  dat <- filter(res, metric == metric_name)
  low <- filter(dat, experiment == "Low data")
  full <- filter(dat, experiment == "Full data")
  limits <- range(c(dat$estimate, low$lower, low$upper, ref[[metric_name]]))
  base <- ggplot(mapping = aes(colour = model, shape = model, fill = model)) +
    geom_hline(yintercept = ref[[metric_name]], linetype = "dashed", linewidth = 0.3, colour = "grey45") +
    scale_colour_manual(values = cols, labels = labels) +
    scale_fill_manual(values = cols, labels = labels) +
    scale_shape_manual(values = pch, labels = labels) +
    coord_cartesian(ylim = limits) +
    theme_report() +
    theme(legend.position = "none")
  panels[[length(panels) + 1]] <- base +
    geom_line(data = low, aes(sample_size, estimate, group = model, linetype = model), linewidth = 0.4) +
    geom_errorbar(data = low, aes(sample_size, ymin = lower, ymax = upper), width = 0.025, linewidth = 0.3) +
    geom_point(data = low, aes(sample_size, estimate), size = 1.5) +
    scale_linetype_manual(values = lty) +
    scale_x_log10(breaks = sort(unique(low$sample_size)), labels = scales::label_comma()) +
    labs(x = "Training positives", y = metric_name)
  panels[[length(panels) + 1]] <- base +
    geom_point(data = full, aes(model, estimate), size = 2) +
    scale_x_discrete(labels = nms) +
    labs(x = paste0("Full training (", format(unique(full$sample_size), big.mark = ","), " positives)"), y = NULL)
}
fig <- wrap_plots(panels, ncol = 2, widths = c(1.2, 1)) +
  plot_annotation(tag_levels = "a", theme = theme(plot.tag = element_text(family = fam, size = 8, face = "bold")))
out <- figure_dir("main")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (ext in c("pdf", "svg", "png", "tiff")) {
  dev <- switch(ext, pdf = cairo_pdf, svg = grDevices::svg, png = ragg::agg_png, tiff = ragg::agg_tiff)
  args <- if (ext == "tiff") list(compression = "lzw") else list()
  do.call(ggsave, c(list(filename = file.path(out, paste0("model_performance.", ext)), plot = fig,
    device = dev, width = 183, height = 105, units = "mm", dpi = 600), args))
}
writeLines(paste("Held-out K562 peak-window discrimination. Panels a and c show mean scores across",
  unique(res$fits[res$experiment == "Low data"]), "training draws",
  "with 95% t intervals for the mean conditional on the shared test cohort. Panels b and d show one full-data",
  "fit per model. Model colours and symbols follow the labelled full-data panels. Dashed horizontal lines show",
  "the fixed JASPAR reference. Within each metric, both experiments use the same vertical scale."),
  file.path(out, "caption.txt"))
