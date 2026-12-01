library(dplyr)
library(tidyr)
library(readr)
source("R/figure_theme.R")
run <- Sys.getenv("CTCF_RUN_DIR", "results/runs/reference")
low <- read_csv(file.path(run, "low_data/test_evaluation/test_metrics.csv"), show_col_types = FALSE)
full <- read_csv(file.path(run, "full_data/final_test_metrics.csv"), show_col_types = FALSE)
ids <- c(PWM = "PWM", Markov = "Markov", Empirical_mixture = "Combined",
  Bayesian_PWM = "BayesianPWM", Bayesian_Dinucleotide = "BayesianDinucleotide")
stopifnot(setequal(full$model, names(ids)), nrow(full) == 5)
counts <- read_csv(file.path(run, "cv/full_data/fold_assignments.csv"), show_col_types = FALSE)
n <- nrow(counts) / 2
full$model <- unname(ids[full$model])
dat <- bind_rows(
  low |> select(sample_size, repetition, model, AUPRC, AUROC) |> mutate(experiment = "Low data"),
  full |> select(model, AUPRC, AUROC) |> mutate(experiment = "Full data", sample_size = n, repetition = 1L)
) |>
  select(experiment, sample_size, repetition, model, AUPRC, AUROC) |>
  pivot_longer(c(AUPRC, AUROC), names_to = "metric", values_to = "score")
res <- dat |>
  group_by(experiment, sample_size, model, metric) |>
  summarise(fits = n(), estimate = mean(score), sd = sd(score), .groups = "drop") |>
  mutate(half_width = if_else(fits > 1, qt(0.975, pmax(1, fits - 1)) * sd / sqrt(fits), NA_real_),
    lower = estimate - half_width, upper = estimate + half_width,
    model = factor(model, levels = names(nms), labels = gsub("\n", " ", nms))) |>
  arrange(sample_size, model, metric) |>
  select(-half_width)
out <- file.path(if (run == "results/runs/reference") "results" else run, "final_results/tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_csv(res, file.path(out, "model_performance.csv"))
labels <- gsub("\n", " ", nms)
draws <- low |>
  select(sample_size, repetition, model, AUPRC, AUROC) |>
  mutate(model = unname(labels[model])) |>
  arrange(sample_size, repetition, match(model, labels))
write_csv(draws, file.path(out, "low_data_by_draw.csv"))
fits <- full |>
  transmute(training_positives = n, model = unname(labels[model]), parameter, AUPRC, AUROC) |>
  arrange(match(model, labels))
write_csv(fits, file.path(out, "full_data_final_fits.csv"))
historical <- file.path(run, "comparisons/full_training_comparison.csv")
if (file.exists(historical)) {
  comparison <- read_csv(historical, show_col_types = FALSE) |>
    mutate(model = unname(labels[ids[model]])) |>
    arrange(match(model, labels))
  write_csv(comparison, file.path(out, "full_data_original_vs_retuned.csv"))
}
