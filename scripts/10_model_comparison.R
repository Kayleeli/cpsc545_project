
# FINAL CROSS-VALIDATION MODEL COMPARISON

# Load empirical mixture results
empirical_summary <- read.csv(
  "results/comparison/parameter_selection/empirical_mixture/combined_summary.csv"
)

# Load Bayesian results
bayesian_summary <- read.csv(
  "results/comparison/parameter_selection/bayesian/bayesian_summary.csv"
)

# Load selected Bayesian kappa values
bayesian_best_kappa <- read.csv(
  "results/comparison/parameter_selection/bayesian/best_kappa_by_sample_size.csv"
)

# Selected empirical lambda
selected_lambda <- 0.75

# Get all training sample sizes
sample_sizes <- sort(unique(empirical_summary$sample_size))

# Create comparison results
comparison_results <- do.call(
  rbind,
  lapply(sample_sizes, function(n) {

    empirical_n <- empirical_summary[
      empirical_summary$sample_size == n,
    ]

    bayesian_n <- bayesian_summary[
      bayesian_summary$sample_size == n,
    ]

    best_bayesian_n <- bayesian_best_kappa[
      bayesian_best_kappa$sample_size == n,
    ]

    # Markov-only baseline: lambda = 0
    markov <- empirical_n[
      empirical_n$lambda == 0,
    ]

    # PWM-only baseline: lambda = 1
    pwm <- empirical_n[
      empirical_n$lambda == 1,
    ]

    # Selected empirical mixture: lambda = 0.75
    mixture <- empirical_n[
      empirical_n$lambda == selected_lambda,
    ]

    # Best Bayesian PWM
    bayesian_pwm <- best_bayesian_n[
      best_bayesian_n$model == "BayesianPWM",
    ]

    # Best Bayesian dinucleotide
    bayesian_dinucleotide <- best_bayesian_n[
      best_bayesian_n$model == "BayesianDinucleotide",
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
        paste0("kappa = ", bayesian_pwm$kappa),
        paste0("kappa = ", bayesian_dinucleotide$kappa)
      ),

      mean_AUPRC = c(
        markov$mean_AUPRC,
        pwm$mean_AUPRC,
        mixture$mean_AUPRC,
        bayesian_pwm$mean_AUPRC,
        bayesian_dinucleotide$mean_AUPRC
      ),

      sd_AUPRC = c(
        markov$sd_AUPRC,
        pwm$sd_AUPRC,
        mixture$sd_AUPRC,
        bayesian_pwm$sd_AUPRC,
        bayesian_dinucleotide$sd_AUPRC
      ),

      mean_AUROC = c(
        markov$mean_AUROC,
        pwm$mean_AUROC,
        mixture$mean_AUROC,
        bayesian_pwm$mean_AUROC,
        bayesian_dinucleotide$mean_AUROC
      ),

      sd_AUROC = c(
        markov$sd_AUROC,
        pwm$sd_AUROC,
        mixture$sd_AUROC,
        bayesian_pwm$sd_AUROC,
        bayesian_dinucleotide$sd_AUROC
      )
    )
  })
)

# Display comparison
print(comparison_results)

# Save comparison table
comparison_path <- file.path(
  "results/comparison/parameter_selection",
  "final_cv_model_comparison.csv"
)

write.csv(
  comparison_results,
  comparison_path,
  row.names = FALSE
)

cat("\nFinal CV comparison saved to:\n")
cat(comparison_path, "\n")
