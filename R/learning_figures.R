root <- Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation")
out <- file.path(root, "report_figures")
source("R/figure_theme.R")
metrics <- c("AUPRC", "AUROC")
path <- file.path(root, "test_evaluation/test_metrics.csv")
ref_path <- file.path(root, "validation_checks/fixed_jaspar_reference.csv")
record <- fromJSON(file.path(root, "report/report_manifest.json"))
audit <- fromJSON(file.path(root, "validation_checks/audit_manifest.json"))
test <- fromJSON(file.path(root, "test_evaluation/test_manifest.json"))
if (audit$inputs$test != test$test_md5 ||
  unname(md5sum(ref_path)) != audit$outputs[["fixed_jaspar_reference.csv"]]) {
  stop("reference scores do not match the recorded test evaluation")
}
if (unname(md5sum(path)) != record$inputs[["test_evaluation/test_metrics.csv"]]) {
  stop("saved test metrics changed")
}
dat <- read_csv(path, show_col_types = FALSE) |>
  mutate(model = factor(model, levels = names(cols))) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "score")
ref <- read_csv(ref_path, show_col_types = FALSE) |>
  select(-model) |>
  pivot_longer(all_of(metrics), names_to = "metric", values_to = "score")
if (nrow(ref) != 2 || any(!is.finite(ref$score)) ||
  any(ref$n_test != unique(dat$n_test))) {
  stop("reference scores must contain both metrics for the same test cohort")
}
sizes <- sort(unique(dat$sample_size))

# the fixed reference has no training-run variation; ribbons describe the log-size trend
figs <- map(metrics, ~ {
  m <- .x
  panels <- map(names(cols), ~ {
    mod <- .x
    ggplot(filter(dat, model == mod, metric == m), aes(sample_size, score)) +
      geom_hline(
        data = filter(ref, metric == m),
        aes(yintercept = score, linetype = "Fixed JASPAR PWM"),
        linewidth = 0.4, colour = "black", show.legend = TRUE
      ) +
      geom_point(aes(colour = model, fill = model, shape = model),
        position = position_jitter(width = 0.015, height = 0, seed = 2026),
        size = 0.8, alpha = 0.7, stroke = 0
      ) +
      geom_smooth(
        method = "lm", formula = y ~ x, colour = "black",
        fill = "grey75", linewidth = 0.3, alpha = 0.4, level = 0.95
      ) +
      facet_wrap(vars(model), labeller = as_labeller(nms)) +
      scale_x_log10(breaks = sizes, labels = label_number(big.mark = ",")) +
      scale_colour_manual(values = cols) +
      scale_fill_manual(values = cols) +
      scale_shape_manual(values = pch) +
      scale_linetype_manual(values = c("Fixed JASPAR PWM" = "dashed")) +
      guides(colour = "none", fill = "none", shape = "none") +
      labs(x = "Training sequences", y = m) +
      theme_report()
  })
  wrap_plots(panels, ncol = 2, guides = "collect") +
    plot_annotation(
      tag_levels = "a",
      theme = theme(plot.tag = element_text(face = "bold", size = 8, family = fam))
    ) &
    theme(legend.position = "top")
}) |>
  set_names(paste0("learning_", tolower(metrics)))

dir.create(out, recursive = TRUE, showWarnings = FALSE)
walk(names(figs), ~ {
  name <- .x
  ggsave(file.path(out, paste0(name, ".pdf")), figs[[name]],
    device = cairo_pdf, width = 183, height = 170, units = "mm", bg = "white"
  )
  ggsave(file.path(out, paste0(name, ".svg")), figs[[name]],
    device = svg, width = 183, height = 170, units = "mm", bg = "white"
  )
  ggsave(file.path(out, paste0(name, ".tiff")), figs[[name]],
    device = agg_tiff, width = 183, height = 170, units = "mm", dpi = 600,
    compression = "lzw", bg = "white"
  )
  ggsave(file.path(out, paste0(name, ".png")), figs[[name]],
    device = agg_png, width = 183, height = 170, units = "mm", dpi = 600, bg = "white"
  )
})
files <- list.files(out, pattern = "^learning_.*[.](pdf|svg|tiff|png)$", full.names = TRUE)
write_json(
  list(
    source = as.list(md5sum(c("R/learning_figures.R", "R/figure_theme.R"))),
    inputs = as.list(md5sum(c(
      path, ref_path, file.path(root, "validation_checks/audit_manifest.json"),
      file.path(root, "test_evaluation/test_manifest.json")
    ))),
    outputs = as.list(setNames(unname(md5sum(files)), basename(files))),
    reference = "fixed JASPAR PWM; no fitting or tuning on project data",
    uncertainty = "95% regression confidence ribbons; fixed reference has no training-run interval",
    trend = "descriptive linear fits against log10 training size; no model selection",
    font = fam, width_mm = 183, png_dpi = 600
  ),
  file.path(out, "learning_figure_manifest.json"),
  pretty = TRUE, auto_unbox = TRUE
)
