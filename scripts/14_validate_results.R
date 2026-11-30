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
catalog <- read.csv(file.path(experiment, "artifact_hashes.csv"))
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
    "scripts/14_validate_results.R",
    "R/report.R", "R/validation.R"
  ))),
  outputs = as.list(setNames(unname(md5sum(files)), basename(files)))
)
write_json(provenance, file.path(output, "audit_manifest.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)

source("R/figure_theme.R")
fig_out <- file.path(experiment, "report_figures")
dir.create(fig_out, recursive = TRUE, showWarnings = FALSE)
sizes <- sort(unique(intervals$sample_size))
path <- file.path(experiment, "validation_checks/chromosome_pwm_differences.csv")
chr <- read_csv(path, show_col_types = FALSE) |>
  mutate(model = factor(model, levels = names(cols))) |>
  pivot_longer(c(delta_auprc, delta_auroc), names_to = "metric", values_to = "score")
ci <- read_csv(file.path(experiment, "validation_checks/exploratory_intervals.csv"),
  show_col_types = FALSE
) |>
  mutate(model = factor(model, levels = names(cols)))

# retain the paired chromosome bootstrap intervals rather than treating chromosomes as training runs
checks <- map(sizes, ~ {
  n <- .x
  panels <- map(c("delta_auprc", "delta_auroc"), ~ {
    m <- .x
    ggplot(filter(chr, sample_size == n, metric == m), aes(model, score)) +
      geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed", colour = "grey50") +
      geom_jitter(aes(colour = model, fill = model, shape = model),
        position = position_jitter(width = 0.15, height = 0, seed = 2026),
        size = 0.8, alpha = 0.7, stroke = 0
      ) +
      geom_errorbar(
        data = filter(ci, sample_size == n, metric == m),
        aes(x = model, ymin = lower_95, ymax = upper_95), inherit.aes = FALSE,
        width = 0.3, linewidth = 0.4, colour = "black"
      ) +
      geom_point(
        data = filter(ci, sample_size == n, metric == m),
        aes(x = model, y = effect), inherit.aes = FALSE, shape = 18, size = 1, colour = "black"
      ) +
      scale_colour_manual(values = cols) +
      scale_fill_manual(values = cols) +
      scale_shape_manual(values = pch) +
      scale_x_discrete(labels = nms, drop = TRUE) +
      scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
      labs(x = NULL, y = paste("Difference in", toupper(sub("delta_", "", m)))) +
      theme_report() +
      theme(legend.position = "none")
  })
  wrap_plots(panels, nrow = 1, guides = "collect") +
    plot_annotation(
      tag_levels = "a",
      theme = theme(plot.tag = element_text(face = "bold", size = 8, family = fam))
    )
}) |>
  set_names(paste0("chromosome_effects_", sizes))


walk(names(checks), ~ {
  name <- .x
  ggsave(file.path(fig_out, paste0(name, ".pdf")), checks[[name]],
    device = cairo_pdf, width = 183, height = 70, units = "mm", bg = "white"
  )
  ggsave(file.path(fig_out, paste0(name, ".svg")), checks[[name]],
    device = svg, width = 183, height = 70, units = "mm", bg = "white"
  )
  ggsave(file.path(fig_out, paste0(name, ".tiff")), checks[[name]],
    device = agg_tiff, width = 183, height = 70, units = "mm", dpi = 600,
    compression = "lzw", bg = "white"
  )
  ggsave(file.path(fig_out, paste0(name, ".png")), checks[[name]],
    device = agg_png, width = 183, height = 70, units = "mm", dpi = 600, bg = "white"
  )
})
files <- list.files(fig_out, pattern = "^chromosome_effects_.*[.](pdf|png|svg|tiff)$", full.names = TRUE)
write_json(
  list(
    source = as.list(md5sum(c("scripts/14_validate_results.R", "R/figure_theme.R"))),
    inputs = as.list(md5sum(file.path(output, c("chromosome_pwm_differences.csv", "exploratory_intervals.csv")))),
    outputs = as.list(setNames(unname(md5sum(files)), basename(files))),
    font = fam, width_mm = 183, png_dpi = 600,
    intervals = "paired chromosome bootstrap; conditional on frozen fits; exploratory"
  ),
  file.path(fig_out, "chromosome_figure_manifest.json"),
  pretty = TRUE, auto_unbox = TRUE
)

source("R/learning_figures.R", local = new.env())
