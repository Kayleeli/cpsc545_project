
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
    # map one base to its complementary base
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
