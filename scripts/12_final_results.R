

# RESULTS FIGURES AND TABLES
#
# Generates:
#   Figure 1: Selected-model CV performance across sample sizes
#   Figure 2: Empirical mixture lambda selection
#   Figure 3: Bayesian kappa selection
#   Figure 4: Final independent test performance
#   CSV tables for selected CV results and final test results

# LOAD PACKAGES AND RESULTS
library(yaml)

empirical <- read.csv(
  "results/comparison/parameter_selection/empirical_mixture/combined_summary.csv"
)

bayesian <- read.csv(
  "results/comparison/parameter_selection/bayesian/bayesian_summary.csv"
)

test_metrics <- read.csv(
  "results/final_test_evaluation/final_test_metrics.csv"
)

# Create output folders
results_dir <- "results/final_results"

figure_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

sample_sizes <- sort(unique(empirical$sample_size))


# BEST BAYESIAN KAPPA AT EACH SAMPLE SIZE

best_bayesian <- do.call(
  rbind,
  lapply(
    split(
      bayesian,
      interaction(
        bayesian$sample_size,
        bayesian$model,
        drop = TRUE
      )
    ),
    function(x) {
      x <- x[
        order(-x$mean_AUPRC, -x$mean_AUROC, x$kappa),
      ]
      x[1, , drop = FALSE]
    }
  )
)

rownames(best_bayesian) <- NULL


# SELECTED-MODEL CV COMPARISON TABLE

selected_results <- do.call(
  rbind,
  lapply(sample_sizes, function(n) {

    emp_n <- empirical[
      empirical$sample_size == n,
    ]

    bayes_n <- best_bayesian[
      best_bayesian$sample_size == n,
    ]

    markov <- emp_n[emp_n$lambda == 0, ]
    pwm <- emp_n[emp_n$lambda == 1, ]
    mixture <- emp_n[emp_n$lambda == 0.75, ]

    bpwm <- bayes_n[
      bayes_n$model == "BayesianPWM",
    ]

    bdinuc <- bayes_n[
      bayes_n$model == "BayesianDinucleotide",
    ]

    data.frame(
      sample_size = n,

      model = c(
        "Markov",
        "PWM",
        "Empirical mixture",
        "Bayesian PWM",
        "Bayesian dinucleotide"
      ),

      parameter = c(
        "lambda = 0",
        "lambda = 1",
        "lambda = 0.75",
        paste0("kappa = ", bpwm$kappa),
        paste0("kappa = ", bdinuc$kappa)
      ),

      mean_AUPRC = c(
        markov$mean_AUPRC,
        pwm$mean_AUPRC,
        mixture$mean_AUPRC,
        bpwm$mean_AUPRC,
        bdinuc$mean_AUPRC
      ),

      sd_AUPRC = c(
        markov$sd_AUPRC,
        pwm$sd_AUPRC,
        mixture$sd_AUPRC,
        bpwm$sd_AUPRC,
        bdinuc$sd_AUPRC
      ),

      mean_AUROC = c(
        markov$mean_AUROC,
        pwm$mean_AUROC,
        mixture$mean_AUROC,
        bpwm$mean_AUROC,
        bdinuc$mean_AUROC
      ),

      sd_AUROC = c(
        markov$sd_AUROC,
        pwm$sd_AUROC,
        mixture$sd_AUROC,
        bpwm$sd_AUROC,
        bdinuc$sd_AUROC
      )
    )
  })
)

write.csv(
  selected_results,
  file.path(table_dir, "selected_cv_results.csv"),
  row.names = FALSE
)

# FIGURE 1: SELECTED MODEL CV PERFORMANCE
model_names <- unique(selected_results$model)

model_symbols <- seq_along(model_names)

png(
  file.path(figure_dir, "Figure1_CV_performance.png"),
  width = 1800,
  height = 850,
  res = 160
)

par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))

# AUPRC panel
plot(
  NA,
  xlim = range(sample_sizes),
  ylim = range(
    selected_results$mean_AUPRC - selected_results$sd_AUPRC,
    selected_results$mean_AUPRC + selected_results$sd_AUPRC
  ),
  xlab = "Training sample size (positive sequences)",
  ylab = "Mean AUPRC",
  main = "AUPRC across training sample sizes"
)

for (i in seq_along(model_names)) {

  d <- selected_results[
    selected_results$model == model_names[i],
  ]

  lines(
    d$sample_size,
    d$mean_AUPRC,
    type = "b",
    pch = model_symbols[i],
    lty = i
  )

  arrows(
    d$sample_size,
    d$mean_AUPRC - d$sd_AUPRC,
    d$sample_size,
    d$mean_AUPRC + d$sd_AUPRC,
    angle = 90,
    code = 3,
    length = 0.04
  )
}

legend(
  "bottomright",
  legend = model_names,
  pch = model_symbols,
  lty = seq_along(model_names),
  cex = 0.75,
  bty = "n"
)

# AUROC panel
plot(
  NA,
  xlim = range(sample_sizes),
  ylim = range(
    selected_results$mean_AUROC - selected_results$sd_AUROC,
    selected_results$mean_AUROC + selected_results$sd_AUROC
  ),
  xlab = "Training sample size (positive sequences)",
  ylab = "Mean AUROC",
  main = "AUROC across training sample sizes"
)

for (i in seq_along(model_names)) {

  d <- selected_results[
    selected_results$model == model_names[i],
  ]

  lines(
    d$sample_size,
    d$mean_AUROC,
    type = "b",
    pch = model_symbols[i],
    lty = i
  )

  arrows(
    d$sample_size,
    d$mean_AUROC - d$sd_AUROC,
    d$sample_size,
    d$mean_AUROC + d$sd_AUROC,
    angle = 90,
    code = 3,
    length = 0.04
  )
}

legend(
  "bottomright",
  legend = model_names,
  pch = model_symbols,
  lty = seq_along(model_names),
  cex = 0.75,
  bty = "n"
)

dev.off()

# FIGURE 2: EMPIRICAL MIXTURE LAMBDA SELECTION
png(
  file.path(figure_dir, "Figure2_lambda_selection.png"),
  width = 1600,
  height = 1100,
  res = 160
)

par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))

for (n in sample_sizes) {

  d <- empirical[
    empirical$sample_size == n,
  ]

  d <- d[order(d$lambda), ]

  plot(
    d$lambda,
    d$mean_AUPRC,
    type = "b",
    pch = 16,
    xlim = c(0, 1),
    ylim = range(d$mean_AUPRC - d$sd_AUPRC,
                 d$mean_AUPRC + d$sd_AUPRC),
    xlab = "Lambda",
    ylab = "Mean AUPRC",
    main = paste("Training size:", n)
  )

  arrows(
    d$lambda,
    d$mean_AUPRC - d$sd_AUPRC,
    d$lambda,
    d$mean_AUPRC + d$sd_AUPRC,
    angle = 90,
    code = 3,
    length = 0.04
  )

  abline(v = 0.75, lty = 2)
}

dev.off()


# FIGURE 3: BAYESIAN KAPPA SELECTION
png(
  file.path(figure_dir, "Figure3_kappa_selection.png"),
  width = 1600,
  height = 1100,
  res = 160
)

par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))

for (n in sample_sizes) {

  d <- bayesian[
    bayesian$sample_size == n,
  ]

  pwm_d <- d[d$model == "BayesianPWM", ]
  dinuc_d <- d[d$model == "BayesianDinucleotide", ]

  kappa_values <- sort(unique(d$kappa))
  x_values <- log10(kappa_values + 1)

  y_range <- range(
    d$mean_AUPRC - d$sd_AUPRC,
    d$mean_AUPRC + d$sd_AUPRC
  )

  plot(
    x_values,
    rep(NA_real_, length(x_values)),
    type = "n",
    ylim = y_range,
    xlab = "Kappa",
    ylab = "Mean AUPRC",
    main = paste("Training size:", n),
    xaxt = "n"
  )

  axis(
    1,
    at = x_values,
    labels = kappa_values
  )

  lines(
    log10(pwm_d$kappa + 1),
    pwm_d$mean_AUPRC,
    type = "b",
    pch = 16,
    lty = 1
  )

  lines(
    log10(dinuc_d$kappa + 1),
    dinuc_d$mean_AUPRC,
    type = "b",
    pch = 17,
    lty = 2
  )

  legend(
    "bottomright",
    legend = c("Bayesian PWM", "Bayesian dinucleotide"),
    pch = c(16, 17),
    lty = c(1, 2),
    cex = 0.75,
    bty = "n"
  )
}

dev.off()


# FIGURE 4: FINAL INDEPENDENT TEST PERFORMANCE

png(
  file.path(figure_dir, "Figure4_final_test_performance.png"),
  width = 1500,
  height = 850,
  res = 160
)

par(mfrow = c(1, 2), mar = c(9, 5, 4, 1))

test_metrics <- test_metrics[
  order(test_metrics$AUPRC, decreasing = TRUE),
]

# AUPRC
barplot(
  test_metrics$AUPRC,
  names.arg = test_metrics$model,
  las = 2,
  ylab = "AUPRC",
  main = "Independent test AUPRC",
  ylim = c(0, max(test_metrics$AUPRC) * 1.12)
)

# AUROC
barplot(
  test_metrics$AUROC,
  names.arg = test_metrics$model,
  las = 2,
  ylab = "AUROC",
  main = "Independent test AUROC",
  ylim = c(0, max(test_metrics$AUROC) * 1.12)
)

dev.off()

# SAVE FINAL TEST TABLE
write.csv(
  test_metrics,
  file.path(table_dir, "final_test_results.csv"),
  row.names = FALSE
)

# SAVE COMPLETE RESULTS SUMMARY

cat("RESULTS FIGURES AND TABLES COMPLETED\n")

cat("\nFigures saved in:\n")
cat(figure_dir, "\n")

cat("\nTables saved in:\n")
cat(table_dir, "\n")

cat("\nFinal independent test results:\n")
print(test_metrics)

cat("\nSelected cross-validation results:\n")
print(selected_results)
