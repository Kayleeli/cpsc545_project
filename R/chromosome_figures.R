experiment <- Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation")
output <- file.path(experiment, "validation_checks")
source("R/figure_theme.R")
fig_out <- figure_dir("chromosome_checks")
dir.create(fig_out, recursive = TRUE, showWarnings = FALSE)

path <- file.path(experiment, "validation_checks/chromosome_pwm_differences.csv")
chr <- read_csv(path, show_col_types = FALSE) |>
  mutate(model = factor(model, levels = names(cols))) |>
  pivot_longer(c(delta_auprc, delta_auroc), names_to = "metric", values_to = "score")
ci <- read_csv(file.path(experiment, "validation_checks/exploratory_intervals.csv"),
  show_col_types = FALSE
) |>
  mutate(model = factor(model, levels = names(cols)))

sizes <- sort(unique(ci$sample_size))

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
    source = as.list(md5sum(c("R/chromosome_figures.R", "R/figure_theme.R"))),
    inputs = as.list(md5sum(file.path(output, c("chromosome_pwm_differences.csv", "exploratory_intervals.csv")))),
    outputs = as.list(setNames(unname(md5sum(files)), basename(files))),
    font = fam, width_mm = 183, png_dpi = 600,
    intervals = "paired chromosome bootstrap; conditional on frozen fits; exploratory"
  ),
  file.path(fig_out, "chromosome_figure_manifest.json"),
  pretty = TRUE, auto_unbox = TRUE
)
