# Calculate classification performance metrics
# labels True class labels ("positive" or "negative")
# scores Model prediction scores
# returns AUPRC and AUROC

calculate_metrics <- function(labels, scores) {

    if (length(labels) != length(scores)) {
        stop("Labels and scores must have the same length.")
    }

    if (anyNA(labels) || anyNA(scores)) {
        stop("Labels and scores cannot contain missing values.")
    }

    if (!all(labels %in% c("positive", "negative"))) {
        stop("Labels must be positive or negative.")
    }

    positive_scores <- scores[labels == "positive"]
    negative_scores <- scores[labels == "negative"]

    if (length(positive_scores) == 0 || length(negative_scores) == 0) {
        stop("Both positive and negative examples are required.")
    }

    pr <- PRROC::pr.curve(
        scores.class0 = positive_scores,
        scores.class1 = negative_scores,
        curve = FALSE
    )

    roc <- PRROC::roc.curve(
        scores.class0 = positive_scores,
        scores.class1 = negative_scores,
        curve = FALSE
    )

    return(data.frame(
        AUPRC = pr$auc.davis.goadrich,
        AUROC = roc$auc
    ))
}

# Score sequences using a PWM model
score_pwm_dataset <- function(sequences, pwm, background) {
    vapply(
        sequences,
        function(sequence) scan_pwm(sequence, pwm, background)$score,
        numeric(1)
    )
}

# Score sequences using a Markov model
score_markov_dataset <- function(sequences, initial_probs,
                                 transition_probs, background) {
    vapply(
        sequences,
        function(sequence) {
            scan_markov(
                sequence, initial_probs, transition_probs, background
            )$score
        },
        numeric(1)
    )
}

# Evaluate PWM and Markov models on a single fold of cross-validation
evaluate_pwm_markov_fold <- function(
    training_data,
    validation_data,
    jaspar_pwm,
    background,
    pwm_pseudocount = 1,
    dinucleotide_pseudocount = 0.5
) {

    # Extract positive training sequences
    train_positive <- training_data[
        training_data$label == "positive", ]

    if (nrow(train_positive) == 0) {
        stop("No positive training sequences in this fold.")
    }

    # Align motifs
    aligned_train <- align_motifs(
        train_positive,
        jaspar_pwm,
        background
    )

    # Train PWM
    pwm_counts <- count_motifs(
        aligned_train$aligned_motif
    )

    trained_pwm <- estimate_pwm_probs(
        pwm_counts,
        pseudocount = pwm_pseudocount
    )

    # Train Markov model
    transition_counts <- count_dinucleotide_transitions(
        aligned_train$aligned_motif
    )

    transition_probs <- estimate_transition_probs(
        transition_counts,
        pseudocount = dinucleotide_pseudocount
    )

    initial_probs <- estimate_initial_probs(
        aligned_train$aligned_motif,
        pseudocount = dinucleotide_pseudocount
    )

    # Score validation sequences
    pwm_scores <- score_pwm_dataset(
        validation_data$sequence,
        trained_pwm,
        background
    )

    markov_scores <- score_markov_dataset(
        validation_data$sequence,
        initial_probs,
        transition_probs,
        background
    )

    # Calculate performance metrics
    pwm_metrics <- calculate_metrics(
        validation_data$label,
        pwm_scores
    )

    markov_metrics <- calculate_metrics(
        validation_data$label,
        markov_scores
    )

    # Return results
    data.frame(
        model = c("PWM", "Markov"),
        AUPRC = c(pwm_metrics$AUPRC, markov_metrics$AUPRC),
        AUROC = c(pwm_metrics$AUROC, markov_metrics$AUROC),
        n_training = nrow(train_positive),
        n_validation = nrow(validation_data)
    )
}

# Combined
# Score sequences using the combined PWM-Markov model
score_combined_dataset <- function(
    sequences,
    pwm,
    background,
    initial_probs,
    transition_probs,
    lambda
) {
    vapply(
        sequences,
        function(sequence) {
            scan_combined(
                sequence,
                pwm,
                background,
                initial_probs,
                transition_probs,
                lambda
            )$score
        },
        numeric(1)
    )
}


# Train and evaluate the combined model within one CV fold
evaluate_combined_fold <- function(
    training_data,
    validation_data,
    jaspar_pwm,
    background,
    lambda_values,
    pwm_pseudocount = 1,
    dinucleotide_pseudocount = 0.5
) {

    # Extract positive training sequences
    train_positive <- training_data[
        training_data$label == "positive", ]

    if (nrow(train_positive) == 0) {
        stop("No positive training sequences in this fold.")
    }

    # Align motifs using the reference JASPAR PWM
    aligned_train <- align_motifs(
        train_positive,
        jaspar_pwm,
        background
    )

    # Train empirical PWM
    pwm_counts <- count_motifs(
        aligned_train$aligned_motif
    )

    trained_pwm <- estimate_pwm_probs(
        pwm_counts,
        pseudocount = pwm_pseudocount
    )

    # Train first-order Markov model
    transition_counts <- count_dinucleotide_transitions(
        aligned_train$aligned_motif
    )

    transition_probs <- estimate_transition_probs(
        transition_counts,
        pseudocount = dinucleotide_pseudocount
    )

    initial_probs <- estimate_initial_probs(
        aligned_train$aligned_motif,
        pseudocount = dinucleotide_pseudocount
    )

    # Evaluate each lambda value
    lambda_results <- lapply(lambda_values, function(lambda) {

        combined_scores <- score_combined_dataset(
            validation_data$sequence,
            trained_pwm,
            background,
            initial_probs,
            transition_probs,
            lambda
        )

        metrics <- calculate_metrics(
            validation_data$label,
            combined_scores
        )

        data.frame(
            model = "Combined",
            lambda = lambda,
            AUPRC = metrics$AUPRC,
            AUROC = metrics$AUROC,
            n_training = nrow(train_positive),
            n_validation = nrow(validation_data)
        )
    })

    do.call(rbind, lambda_results)
}
