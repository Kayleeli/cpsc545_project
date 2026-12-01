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

source("R/figure_theme.R")

root <- Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation")
out <- figure_dir("low_data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
metrics <- c("AUPRC", "AUROC")

path <- file.path(root, "test_evaluation/test_metrics.csv")
record <- fromJSON(file.path(root, "report/report_manifest.json"))
if (!matches_csv_hash(path, record$inputs[["test_evaluation/test_metrics.csv"]])) {
  stop("saved test metrics changed")
}
dat <- read_csv(path, show_col_types = FALSE) |>
  mutate(model = factor(model, levels = names(cols))) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "score")
sizes <- sort(unique(dat$sample_size))

pwm <- dat |>
  filter(model == "PWM") |>
  select(sample_size, repetition, metric, pwm = score)
paired <- dat |>
  filter(model != "PWM") |>
  left_join(pwm, by = c("sample_size", "repetition", "metric")) |>
  mutate(score = score - pwm)
dat <- bind_rows(repetitions = dat, paired_pwm = paired, .id = "kind")

# these intervals condition on the fixed training pool and shared test cohort
res <- dat |>
  summarise(
    count = n(), mean = mean(score), se = sd(score) / sqrt(count),
    .by = c(kind, sample_size, model, metric)
  ) |>
  mutate(lo = mean - qt(0.975, count - 1) * se, hi = mean + qt(0.975, count - 1) * se)
spec <- crossing(kind = c("repetitions", "paired_pwm"), sample_size = sizes)
figs <- pmap(spec, ~ {
  k <- ..1
  n <- ..2
  panels <- map(metrics, ~ {
    m <- .x
    ggplot(filter(dat, kind == k, sample_size == n, metric == m), aes(model, score)) +
      geom_jitter(aes(colour = model, fill = model, shape = model),
        position = position_jitter(width = 0.15, height = 0, seed = 2026),
        size = 0.8, alpha = 0.7, stroke = 0
      ) +
      geom_errorbar(
        data = filter(res, kind == k, sample_size == n, metric == m),
        aes(x = model, ymin = lo, ymax = hi), inherit.aes = FALSE,
        width = 0.3, linewidth = 0.4, colour = "black"
      ) +
      geom_point(
        data = filter(res, kind == k, sample_size == n, metric == m),
        aes(x = model, y = mean), inherit.aes = FALSE, shape = 18, size = 1, colour = "black"
      ) +
      scale_colour_manual(values = cols) +
      scale_fill_manual(values = cols) +
      scale_shape_manual(values = pch) +
      scale_x_discrete(labels = nms) +
      scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
      labs(x = NULL, y = if (k == "repetitions") m else paste("Difference in", m)) +
      theme_report() +
      theme(legend.position = "none")
  })
  wrap_plots(panels, nrow = 1, guides = "collect") +
    plot_annotation(
      tag_levels = "a",
      theme = theme(plot.tag = element_text(face = "bold", size = 8, family = fam))
    )
}) |>
  set_names(paste(spec$kind, spec$sample_size, sep = "_"))

# cv settings are discrete choices, so show selections without a mean interval
choices <- read_csv(file.path(root, "selected_parameters.csv"), show_col_types = FALSE) |>
  mutate(model = factor(model, levels = names(cols)))
panels <- map(c("Combined", "BayesianPWM", "BayesianDinucleotide"), ~ {
  mod <- .x
  ggplot(filter(choices, model == mod), aes(factor(sample_size), factor(parameter))) +
    geom_jitter(aes(colour = model, fill = model, shape = model),
      position = position_jitter(width = 0.15, height = 0.1, seed = 2026),
      size = 0.8, alpha = 0.7, stroke = 0
    ) +
    facet_wrap(vars(model), labeller = as_labeller(nms)) +
    scale_colour_manual(values = cols) +
    scale_fill_manual(values = cols) +
    scale_shape_manual(values = pch) +
    labs(
      x = "Training sequences",
      y = if (mod == "Combined") "PWM weight" else "Prior strength"
    ) +
    theme_report() +
    theme(legend.position = "none")
})
figs$cv_choices <- wrap_plots(panels, nrow = 1, guides = "collect") +
  plot_annotation(
    tag_levels = "a",
    theme = theme(plot.tag = element_text(face = "bold", size = 8, family = fam))
  )

walk(names(figs), ~ {
  name <- .x
  h <- if (startsWith(name, "learning_")) 170 else 70
  ggsave(file.path(out, paste0(name, ".pdf")), figs[[name]],
    device = cairo_pdf, width = 183, height = h, units = "mm", bg = "white"
  )
  ggsave(file.path(out, paste0(name, ".svg")), figs[[name]],
    device = svg, width = 183, height = h, units = "mm", bg = "white"
  )
  ggsave(file.path(out, paste0(name, ".tiff")), figs[[name]],
    device = agg_tiff, width = 183, height = h, units = "mm", dpi = 600,
    compression = "lzw", bg = "white"
  )
  ggsave(file.path(out, paste0(name, ".png")), figs[[name]],
    device = agg_png, width = 183, height = h, units = "mm", dpi = 600, bg = "white"
  )
})
write_csv(res, file.path(out, "training_mean_ci.csv"))
files <- list.files(out, pattern = "[.](pdf|png|svg|tiff|csv)$", full.names = TRUE) |>
  keep(~ !grepl("^(chromosome_effects_|learning_)", basename(.x)))
write_json(
  list(
    source = as.list(md5sum(c("scripts/16_plot_results.R", "R/figure_theme.R"))),
    inputs = as.list(md5sum(c(
      file.path(root, "test_evaluation/test_metrics.csv"),
      file.path(root, "selected_parameters.csv")
    ))),
    outputs = as.list(setNames(unname(md5sum(files)), basename(files))),
    font = fam, width_mm = 183, png_dpi = 600,
    training_ci = "t intervals across training draws conditional on fixed train/test data",
    trend = "descriptive linear fits against log10 training size; no model selection"
  ),
  file.path(out, "figure_manifest.json"),
  pretty = TRUE, auto_unbox = TRUE
)


# script 14 creates reference scores on a fresh run and finalizes these panels
if (file.exists(file.path(root, "validation_checks/fixed_jaspar_reference.csv"))) {
  source("R/learning_figures.R", local = new.env())
}

source("R/integrated_figure.R", local = new.env())
source("R/cv_figures.R", local = new.env())

source("R/chromosome_figures.R", local = new.env())
