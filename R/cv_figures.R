library(dplyr)
library(tidyr)
library(ggplot2)
source("R/figure_theme.R")
cv <- file.path(Sys.getenv("CTCF_RUN_DIR", "results/runs/reference"), "cv/low_data")
mix <- read.csv(file.path(cv, "combined_summary.csv"))
bay <- read.csv(file.path(cv, "bayesian_summary.csv"))
best <- bind_rows(mix |> mutate(model = case_when(lambda == 0 ~ "Markov", lambda == 1 ~ "PWM", TRUE ~ "Combined")), bay) |>
  group_by(sample_size, model) |> slice_max(mean_AUPRC, n = 1, with_ties = FALSE) |> ungroup()
dat <- best |> pivot_longer(matches("^(mean|sd)_"), names_to = c(".value", "metric"), values_to = "value", names_sep = "_")
labs_model <- gsub("\n", " ", nms)
base <- ggplot(mapping = aes(colour = model, shape = model, linetype = model, fill = model)) +
  scale_colour_manual(values = cols, labels = labs_model, breaks = names(cols)) +
  scale_shape_manual(values = pch, labels = labs_model, breaks = names(cols)) +
  scale_linetype_manual(values = lty, labels = labs_model, breaks = names(cols)) +
  scale_fill_manual(values = cols, labels = labs_model, breaks = names(cols)) +
  theme_report()
p1 <- base + geom_line(data = dat, aes(sample_size, mean), linewidth = 0.4) +
  geom_errorbar(data = dat, aes(sample_size, ymin = mean - sd, ymax = mean + sd), width = 0.02, linewidth = 0.3) +
  geom_point(data = dat, aes(sample_size, mean), size = 1.4) +
  facet_wrap(~metric, scales = "free_y") + scale_x_log10(breaks = sort(unique(dat$sample_size))) +
  labs(x = "Training positives", y = "Mean validation score")
mix$model <- "Combined"
sizes <- sort(unique(mix$sample_size))
p2 <- lapply(sizes, function(n) {
  mix <- filter(mix, sample_size == n)
  base + geom_line(data = mix, aes(lambda, mean_AUPRC), linewidth = 0.4) +
  geom_errorbar(data = mix, aes(lambda, ymin = mean_AUPRC - sd_AUPRC, ymax = mean_AUPRC + sd_AUPRC), width = 0.03, linewidth = 0.3) +
  geom_point(data = mix, aes(lambda, mean_AUPRC), size = 1.5) +
  geom_vline(data = filter(best, model == "Combined", sample_size == n), aes(xintercept = lambda), linewidth = 0.3, linetype = "dashed") +
  labs(title = paste(format(n, big.mark = ","), "training positives"), x = expression("PWM weight"~(lambda)), y = "Mean validation AUPRC") + theme(legend.position = "none", plot.title = element_text(size = 7))
})
ticks <- intersect(c(0, 1, 10, 100, 1000), unique(bay$kappa))
p3 <- lapply(sizes, function(n) {
  bay <- filter(bay, sample_size == n)
  base + geom_line(data = bay, aes(log10(1 + kappa), mean_AUPRC), linewidth = 0.4) +
  geom_point(data = bay, aes(log10(1 + kappa), mean_AUPRC), size = 1.4) +
  scale_x_continuous(breaks = log10(1 + ticks), labels = ticks) +
  labs(title = paste(format(n, big.mark = ","), "training positives"), x = expression("Prior strength"~(kappa)), y = "Mean validation AUPRC") +
    theme(plot.title = element_text(size = 7))
})
p2 <- patchwork::wrap_plots(p2, ncol = 2)
p3 <- patchwork::wrap_plots(p3, ncol = 2, guides = "collect") & theme(legend.position = "top")
figs <- list(figure1_cv_performance = p1, figure2_mixture_weight = p2, figure3_prior_strength = p3)
out <- figure_dir("training_cv")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (name in names(figs)) {
  for (ext in c("pdf", "svg", "png", "tiff")) {
    dev <- switch(ext, pdf = cairo_pdf, svg = grDevices::svg, png = ragg::agg_png, tiff = ragg::agg_tiff)
    extra <- if (ext == "tiff") list(compression = "lzw") else list()
    do.call(ggsave, c(list(filename = file.path(out, paste0(name, ".", ext)), plot = figs[[name]],
      device = dev, width = 183, height = if (name == names(figs)[1]) 76 else 155, units = "mm", dpi = 600), extra))
  }
}
writeLines(c("Figure 1. Mean validation performance at the settings selected by average CV AUPRC for each training size. Bars show one SD across fold scores.",
  "Figure 2. Mean validation AUPRC across mixture weights. Bars show one SD across fold scores. Dashed lines mark selected weights.",
  "Figure 3. Mean validation AUPRC for both Bayesian models across all tested prior strengths. Horizontal spacing follows log10(1 + kappa)."),
  file.path(out, "captions.txt"))
