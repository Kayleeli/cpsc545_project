
# count nucleotide transitions at each motif position
count_dinucleotide_transitions <- function(sequences) {
    if (!length(sequences) || anyNA(sequences) ||
        any(nchar(sequences) != nchar(sequences[1])) || nchar(sequences[1]) < 2L) {
        stop("Sequences must share a length of at least two bases.")
    }
    motif_length <- nchar(sequences[1])
    bases <- c("A", "C", "G", "T")

    counts <- array(
        0,
        dim = c(motif_length - 1L, 4, 4),
        dimnames = list(
            paste0("position_", seq_len(motif_length - 1L)),
            bases,
            bases
        )
    )

    for (sequence in sequences) {

        sequence <- toupper(sequence)
        check_sequence(sequence)

        for (i in seq_len(motif_length - 1L)) {

            first_base <- substr(sequence, i, i)
            second_base <- substr(sequence, i + 1, i + 1)

            counts[i, first_base, second_base] <-
                counts[i, first_base, second_base] + 1
        }
    }

    return(counts)
}

# estimate position-specific conditional dinucleotide probabilities
estimate_transition_probs <- function(counts, pseudocount = 0.5) {
    if (length(pseudocount) != 1L || !is.finite(pseudocount) || pseudocount < 0) {
        stop("Pseudocount must be a non-negative finite number.")
    }
    if (length(dim(counts)) != 3L || any(dim(counts) < 1L) ||
        any(dim(counts)[2:3] != 4L) || any(!is.finite(counts)) || any(counts < 0)) {
        stop("Counts must be a non-negative position by four by four array.")
    }
    counts <- counts + pseudocount

    totals <- apply(counts, c(1, 2), sum)
    if (any(totals == 0)) stop("Empty transition rows require a positive pseudocount.")

    probabilities <- counts / array(
        totals,
        dim = dim(counts)
    )

    return(probabilities)
}

# calculate background probabilities for all 16 dinucleotides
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

# estimate probabilities of the first nucleotide in a motif
estimate_initial_probs <- function(sequences, pseudocount = 0.5) {

    bases <- c("A", "C", "G", "T")

    counts <- table(factor(
        substr(sequences, 1, 1),
        levels = bases
    ))

    counts <- counts + pseudocount

    probabilities <- counts / sum(counts)

    return(probabilities)
}

# score a sequence using the markov model
score_markov <- function(sequence, initial_probs,
                         transition_probs, background) {

    sequence <- toupper(sequence)
    check_sequence(sequence)

    if (nchar(sequence) != dim(transition_probs)[1] + 1) {
        stop("Sequence length must match Markov model length.")
    }

    bases <- strsplit(sequence, NULL)[[1]]

    # calculate probability of the first nucleotide
    initial_score <- log(
        unname(initial_probs[bases[1]]) / unname(background[bases[1]])
    )

    # calculate conditional transition scores
    transition_scores <- numeric(dim(transition_probs)[1])

    for (i in seq_len(dim(transition_probs)[1])) {

        current_base <- bases[i]
        next_base <- bases[i + 1]

        motif_prob <- transition_probs[
            i, current_base, next_base
        ]

        background_prob <- unname(background[next_base])

        transition_scores[i] <- log(
            motif_prob / background_prob
        )
    }

    return(initial_score + sum(transition_scores))
}

# scan a sequence using the markov model
scan_markov <- function(sequence, initial_probs,
                        transition_probs, background) {

    sequence <- toupper(sequence)
    check_sequence(sequence)

    motif_length <- dim(transition_probs)[1] + 1
    sequence_length <- nchar(sequence)

    if (sequence_length < motif_length) {
        stop("Sequence length must be greater than or equal to motif length.")
    }

    best_score <- -Inf
    best_position <- NA
    best_strand <- NA

    for (i in seq_len(sequence_length - motif_length + 1)) {

        window <- substr(sequence, i, i + motif_length - 1)

        forward_score <- score_markov(
            window,
            initial_probs,
            transition_probs,
            background
        )

        reverse_window <- reverse_complement(window)

        reverse_score <- score_markov(
            reverse_window,
            initial_probs,
            transition_probs,
            background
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
