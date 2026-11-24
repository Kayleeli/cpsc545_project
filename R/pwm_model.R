
# score a sequence under pwm compared to a background distribution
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


# scan pwm across a sequence and return the best score and position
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

# load jaspar pwm and convert counts to probabilities
load_jaspar_pwm <- function(pwm_file, pseudocount = 1) {

    lines <- readLines(pwm_file)

    base_lines <- lines[grepl("^[ACGT]\\s*\\[", lines)]

    if (length(base_lines) != 4) {
        stop("PWM file must contain exactly 4 lines for A, C, G, T.")
    }

    pwm_counts <- sapply(base_lines, function(line) {
        as.numeric(strsplit(
            trimws(gsub("[^0-9]", " ", line)),
            "\\s+"
        )[[1]])
    })

    base_ids <- substr(base_lines, 1, 1)
    if (!setequal(base_ids, c("A", "C", "G", "T"))) {
        stop("PWM file must contain one row per nucleotide.")
    }
    colnames(pwm_counts) <- base_ids
    pwm_counts <- pwm_counts[, c("A", "C", "G", "T"), drop = FALSE]
    pwm_probs <- estimate_pwm_probs(pwm_counts, pseudocount)

    return(pwm_probs)
}

# count motifs in aligned sequences
count_motifs <- function(sequences) {

    if (length(sequences) == 0) {
        stop("At least one sequence is required.")
    }

    bases <- c("A", "C", "G", "T")
    motif_length <- nchar(sequences[1])

    counts <- matrix(
        0,
        nrow = motif_length,
        ncol = 4,
        dimnames = list(NULL, bases)
    )

    for (sequence in sequences) {

        sequence <- toupper(sequence)
        check_sequence(sequence)

        if (nchar(sequence) != motif_length) {
            stop("All sequences must have the same length.")
        }

        for (i in seq_len(motif_length)) {
            base <- substr(sequence, i, i)

            counts[i, base] <- counts[i, base] + 1
        }
    }

    return(counts)
}

# estimate probabilities of a pwm from counts
estimate_pwm_probs <- function(counts, pseudocount = 1) {

    if (pseudocount < 0 || !is.finite(pseudocount)) {
        stop("Pseudocount must be a non-negative finite number.")
    }

    if (!is.matrix(counts) || ncol(counts) != 4 ||
        any(!is.finite(counts)) || any(counts < 0)) {
        stop("Counts must be a non-negative matrix with four columns.")
    }

    if (any(rowSums(counts) == 0) && pseudocount == 0) {
        stop("Cannot estimate probabilities from empty rows without pseudocounts.")
    }

    counts <- counts + pseudocount

    probabilities <- counts / rowSums(counts)

    return(probabilities)
}

# align positive sequences using the reference pwm
align_motifs <- function(data, pwm, background) {

    if (any(data$label != "positive")) {
        stop("Input data must contain only positive sequences.")
    }

    aligned <- lapply(data$sequence, function(sequence) {

        result <- scan_pwm(sequence, pwm, background)

        motif <- substr(
            sequence,
            result$position,
            result$position + nrow(pwm) - 1
        )

        if (result$strand == "-") {
            motif <- reverse_complement(motif)
        }

        motif
    })

    data$aligned_motif <- unlist(aligned)

    return(data)
}
