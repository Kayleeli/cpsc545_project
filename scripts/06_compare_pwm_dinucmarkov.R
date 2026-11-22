
# Compare PWM and first-order Markov models using 5-fold CV

source("R/data_processing.R")
source("R/sequence_utils.R")
source("R/pwm_model.R")
source("R/dinucleotide_model.R")
source("R/cross_validation.R")
source("R/model_evaluation.R")

# output directory for comparison results
output_dir <- cfg$paths$comparison

# Load configuration and training data
cfg <- read_config("config/config.yaml")

train <- readRDS(
    file.path(cfg$paths$splits, "train.rds")
)

# Validate matched pairs and overlap groups
validate_pairs(train, cfg)


# Load reference PWM and background probabilities
jaspar_pwm <- load_jaspar_pwm(
    file.path(cfg$paths$reference, "MA0139.1.jaspar"),
    pseudocount = cfg$pwm_pseudocount
)

background <- unlist(cfg$background)


# Read evaluation settings
sample_sizes <- cfg$evaluation$sizes
repetitions <- cfg$evaluation$repetitions
folds <- cfg$evaluation$folds

# Set a reproducible base seed
base_seed <- 2026

# Run cross-validation
all_results <- list()
result_index <- 1L

for (size in sample_sizes) {

    message("Sample size: ", size)

    for (rep in seq_len(repetitions)) {

        message(
            "Repetition ", rep, " of ", repetitions
        )

        # Generate separate reproducible seeds
        sample_seed <- base_seed + size * 1000L + rep
        fold_seed <- sample_seed + 100000L

        # Select complete balanced groups
        sample_data <- sample_training_groups(
            train,
            size = size,
            seed = sample_seed
        )

        # Assign complete groups to CV folds
        fold_ids <- assign_cv_folds(
            sample_data,
            folds = folds,
            seed = fold_seed
        )

        # Evaluate each fold
        for (fold in seq_len(folds)) {

            message("  Fold ", fold, " of ", folds)

            training_fold <- sample_data[
                fold_ids != fold,
            ]

            validation_fold <- sample_data[
                fold_ids == fold,
            ]

            # Train and evaluate both models
            fold_results <- evaluate_pwm_markov_fold(
                training_data = training_fold,
                validation_data = validation_fold,
                jaspar_pwm = jaspar_pwm,
                background = background,
                pwm_pseudocount = cfg$pwm_pseudocount,
                dinucleotide_pseudocount =
                    cfg$dinucleotide_pseudocount
            )

            # Record experiment information
            fold_results$sample_size <- size
            fold_results$repetition <- rep
            fold_results$fold <- fold

            all_results[[result_index]] <- fold_results
            result_index <- result_index + 1L
        }
    }
}


# Combine all results
results <- do.call(rbind, all_results)

# Organize columns
results <- results[ , c(
                        "sample_size",
                        "repetition",
                        "fold",
                        "model",
                        "AUPRC",
                        "AUROC",
                        "n_training",
                        "n_validation"
    )
]


# Save all fold-level results
write.csv(
    results,
    file.path(output_dir, "all_fold_metrics.csv"),
    row.names = FALSE
)


# Save separate model results
pwm_results <- results[
    results$model == "PWM",
]

markov_results <- results[
    results$model == "Markov",
]

write.csv(
    pwm_results,
    file.path(output_dir, "pwm_metrics.csv"),
    row.names = FALSE
)

write.csv(
    markov_results,
    file.path(output_dir, "markov_metrics.csv"),
    row.names = FALSE
)


# Calculate mean and standard deviation across repetitions and folds

groups <- unique(results[c("sample_size", "model")])

comparison_summary <- do.call(
    rbind,
    lapply(seq_len(nrow(groups)), function(i) {

        size <- groups$sample_size[i]
        model <- groups$model[i]

        subset_results <- results[
            results$sample_size == size &
                results$model == model,
        ]

        data.frame(
            sample_size = size,
            model = model,
            mean_AUPRC = mean(subset_results$AUPRC),
            sd_AUPRC = sd(subset_results$AUPRC),
            mean_AUROC = mean(subset_results$AUROC),
            sd_AUROC = sd(subset_results$AUROC)
        )
    })
)


# Save comparison summary
write.csv(
    comparison_summary,
    file.path(output_dir, "comparison_summary.csv"),
    row.names = FALSE
)


# Display final summary
message("PWM vs Markov comparison completed!")

print(comparison_summary)

