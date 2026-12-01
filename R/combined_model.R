
# calculate the combined pwm-markov log-likelihood ratio
score_combined <- function(sequence, pwm, background,
                           initial_probs, transition_probs,
                           lambda = 0.5) {

    if (length(lambda) != 1 || !is.numeric(lambda) ||
        is.na(lambda) || lambda < 0 || lambda > 1) {
        stop("Lambda must be a single number between 0 and 1.")
    }

    pwm_score <- score_pwm(
        sequence,
        pwm,
        background
    )

    markov_score <- score_markov(
        sequence,
        initial_probs,
        transition_probs,
        background
    )
    if (lambda == 1) return(pwm_score)
    if (lambda == 0) return(markov_score)

    # weighted log-likelihood ratios
    pwm_component <- log(lambda) + pwm_score
    markov_component <- log1p(-lambda) + markov_score

    # numerically stable log-sum-exp
    max_score <- max(pwm_component, markov_component)
    if (is.infinite(max_score)) return(max_score)

    combined_score <- max_score + log(
        exp(pwm_component - max_score) +
        exp(markov_component - max_score)
    )

    return(combined_score)
}

# scan a sequence using the combined pwm-markov model
scan_combined <- function(sequence, pwm, background,
                          initial_probs, transition_probs,
                          lambda = 0.5) {

    sequence <- toupper(sequence)
    check_sequence(sequence)

    motif_length <- nrow(pwm)
    sequence_length <- nchar(sequence)

    if (motif_length != dim(transition_probs)[1] + 1) {
        stop("PWM and Markov model lengths must match.")
    }

    if (sequence_length < motif_length) {
        stop("Sequence length must be greater than or equal to motif length.")
    }

    best_score <- -Inf
    best_position <- NA
    best_strand <- NA

    for (i in seq_len(sequence_length - motif_length + 1)) {

        window <- substr(
            sequence,
            i,
            i + motif_length - 1
        )

        forward_score <- score_combined(
            window,
            pwm,
            background,
            initial_probs,
            transition_probs,
            lambda
        )

        reverse_window <- reverse_complement(window)

        reverse_score <- score_combined(
            reverse_window,
            pwm,
            background,
            initial_probs,
            transition_probs,
            lambda
        )

        if (forward_score > best_score) {
            best_score <- forward_score
            best_position <- i
            best_strand <- "+"
        }

        if (reverse_score > best_score) {
            best_score <- reverse_score
            best_position <- i
            best_strand <- "-"
        }
    }

    return(list(
        score = best_score,
        position = best_position,
        strand = best_strand
    ))
}
