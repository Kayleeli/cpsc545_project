
# Count adjacent nucleotide pairs at each motif position for dinucleotide analysis
count_dinucleotides <- function(sequences) {

    bases <- c("A", "C", "G", "T")

    dinucleotides <- paste0(
        rep(bases, each = 4),
        rep(bases, times = 4)
    )

    counts <- matrix(
        0,
        nrow = 18,
        ncol = 16,
        dimnames = list(
            paste0("position_", 1:18),
            dinucleotides
        )
    )

    for (sequence in sequences) {

        for (i in 1:18) {

            pair <- substr(sequence, i, i + 1)

            counts[i, pair] <- counts[i, pair] + 1
        }
    }

    return(counts)
}

# Convert dinucleotide counts into probabilities
estimate_dinucleotide_probs <- function(counts, pseudocount = 0.5) {

    counts <- counts + pseudocount

    probabilities <- counts / rowSums(counts)

    return(probabilities)
}

# Calculate background probabilities for all 16 dinucleotides
calculate_background_dinuc <- function(background) {

    bases <- c("A", "C", "G", "T")

    dinucleotides <- paste0(
        rep(bases, each = 4),
        rep(bases, times = 4)
    )

    background_probs <- vapply(dinucleotides, function(pair) {

        first_base <- substr(pair, 1, 1)
        second_base <- substr(pair, 2, 2)

        unname(background[first_base] * background[second_base])

    }, numeric(1))

    names(background_probs) <- dinucleotides

    return(background_probs)
}

# Score a sequence using the dinucleotide log-likelihood ratio
score_dinuc <- function(sequence, dinuc_probs, background_dinuc) {

    sequence <- toupper(sequence)
    check_sequence(sequence)

    if (nchar(sequence) != nrow(dinuc_probs) + 1) {
        stop("Sequence length must match dinucleotide model length.")
    }

    scores <- numeric(nrow(dinuc_probs))

    for (i in seq_len(nrow(dinuc_probs))) {

        pair <- substr(sequence, i, i + 1)

        motif_prob <- dinuc_probs[i, pair]
        background_prob <- background_dinuc[pair]

        scores[i] <- log(motif_prob / background_prob)
    }

    return(sum(scores))
}


# Scan a sequence using the dinucleotide model
scan_dinuc <- function(sequence, dinuc_probs, background_dinuc) {

    sequence <- toupper(sequence)
    check_sequence(sequence)

    motif_length <- nrow(dinuc_probs) + 1
    sequence_length <- nchar(sequence)

    if (sequence_length < motif_length) {
        stop("Sequence length must be greater than or equal to motif length.")
    }

    best_score <- -Inf
    best_position <- NA
    best_strand <- NA

    for (i in seq_len(sequence_length - motif_length + 1)) {

        window <- substr(sequence, i, i + motif_length - 1)

        forward_score <- score_dinuc(
            window,
            dinuc_probs,
            background_dinuc
        )

        reverse_window <- reverse_complement(window)

        reverse_score <- score_dinuc(
            reverse_window,
            dinuc_probs,
            background_dinuc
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