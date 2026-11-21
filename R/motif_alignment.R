
# check for errors in the motif sequence
check_sequence <- function(motif) {
    if (!nzchar(motif) || grepl("[^ACGT]", motif)) {
        stop("Motif must contain only A, C, G, or T and cannot be empty.")
    }
}

# the reverse complement of a motif
reverse_complement <- function(motif) {
    motif <- toupper(motif)
    check_sequence(motif)
    complement <- function(nucleotide) {
        switch(nucleotide,
            "A" = "T",
            "T" = "A",
            "G" = "C",
            "C" = "G")
    }
    reverse_motif <- rev(strsplit(motif, NULL)[[1]])
    paste(sapply(reverse_motif, complement), collapse = "")
}

# score a sequcne under pwm compared to a background distribution
score_pwm <- function(sequence, pwm, background) {
    sequence <- toupper(sequence)
    check_sequence(sequence)

    if (nchar(sequence) != nrow(pwm)) {
        stop("Sequence length must match PWM length.")
    }

    bases <- strsplit(sequence, NULL)[[1]]
    positions <- seq_along(bases)

    motif_probs <- pwm[cbind(positions, match(bases, colnames(pwm)))]
    background_probs <- background[bases]

    sum(log(motif_probs / background_probs))
}


# scan PWM across a sequence and return the best score and position
scan_pwm <- function(sequence, pwm, background) {
    sequence <- toupper(sequence)
    check_sequence(sequence)

    motif_length <- nrow(pwm)
    sequence_length <- nchar(sequence)

    if (sequence_length < motif_length) {
        stop("Sequence length must be greater than or equal to PWM length.")
    }

    best_score <- -Inf
    best_position <- NA
    best_strand <- NA

    for (i in seq_len(sequence_length - motif_length + 1)) {

        window <- substr(sequence, i, i + motif_length - 1)

        forward_score <- score_pwm(window, pwm, background)

        reverse_window <- reverse_complement(window)
        reverse_score <- score_pwm(reverse_window, pwm, background)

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

    list(
        score = best_score,
        position = best_position,
        strand = best_strand
    )
}

