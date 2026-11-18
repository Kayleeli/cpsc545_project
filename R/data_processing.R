
#' Load and validate the repository configuration
#' @param path Path to the YAML configuration file
#' @return Named configuration list
read_config <- function(path = "config/config.yaml") {
  cfg <- yaml::read_yaml(path)
  width <- cfg$positive$window_length

  # Validate the genome, sampling parameters, and train/test proportions
  if (!identical(cfg$genome$assembly, "GRCh38") ||
      !identical(cfg$positive$method, "summit_midpoint_fallback") ||
      !identical(cfg$negative$strategy, "same_chromosome_gc_grid") ||
      !whole(cfg$seed, 0) ||
      !whole(width, 1) ||
      width %% 2 != 1 ||
      !whole(cfg$motif_length, 2) ||
      cfg$motif_length > width ||
      !whole(cfg$negative$candidates_per_positive, 1) ||
      !between(cfg$negative$gc_tolerance, 0, 1) ||
      !between(cfg$split$train, 0, 1) ||
      cfg$split$train %in% c(0, 1) ||
      !between(cfg$split$test, 0, 1) ||
      abs(cfg$split$train + cfg$split$test - 1) > 1e-10) {
    stop("Invalid assembly, selection method, seed, lengths, sampling or split settings.")
  }

  cfg
}


#' Check whether a value falls within an inclusive numeric range
#' @param x Value to check
#' @param lo Minimum allowed value
#' @param hi Maximum allowed value
#' @return TRUE if x is a finite scalar within the range
between <- function(x, lo, hi) {
  is.numeric(x) &&
    length(x) == 1L &&
    is.finite(x) &&
    x >= lo &&
    x <= hi
}


#' Check whether a value is an integer above a minimum
#' @param x Value to check
#' @param lo Minimum allowed value
#' @return TRUE if x is a valid whole number
whole <- function(x, lo) {
  between(x, lo, .Machine$integer.max) && x == floor(x)
}


#' Standardize primary nuclear chromosome names
#' @param x Character vector of chromosome names
#' @return Canonical chromosome names, or NA for unsupported chromosomes
canonical_chromosome <- function(x) {
  x <- sub("^chr", "", x)

  ifelse(
    x %in% c(as.character(1:22), "X", "Y"),
    paste0("chr", x),
    NA_character_
  )
}


#' Read narrowPeak data and retain primary nuclear chromosomes
#' @param path Plain or gzip-compressed narrowPeak file
#' @return Data frame of one-based inclusive intervals and summit coordinates
read_peaks <- function(path) {
  peaks <- utils::read.delim(
    path,
    header = FALSE,
    quote = "",
    comment.char = "",
    colClasses = "character"
  )

  if (ncol(peaks) != 10L || !nrow(peaks)) {
    stop("Expected ten narrowPeak columns.")
  }

  # Validate genomic start, end, and summit offset fields
  fields <- peaks[c(2, 3, 10)]

  if (!all(vapply(
    fields,
    function(x) all(!is.na(x) & grepl("^-?[0-9]+$", x)),
    logical(1)
  ))) {
    stop("Invalid narrowPeak integer.")
  }

  coordinates <- lapply(
    fields,
    function(x) suppressWarnings(as.integer(x))
  )

  start <- coordinates[[1]]
  end <- coordinates[[2]]
  offset <- coordinates[[3]]

  if (anyNA(c(start, end, offset)) ||
      any(start < 0 |
          end <= start |
          offset < -1 |
          offset > end - start)) {
    stop("Invalid narrowPeak coordinates or summit offsets.")
  }

  chromosome <- canonical_chromosome(peaks[[1]])
  at_end <- offset == end - start

  if (any(at_end)) {
    warning(
      sum(at_end),
      " summit offsets point one base past the peak; using midpoints."
    )
  }

  # Convert BED coordinates to one-based inclusive coordinates
  summit <- start + 1 + ifelse(
    offset == -1 | at_end,
    (end - start - 1) %/% 2,
    offset
  )

  result <- data.frame(
    chromosome,
    start = start + 1,
    end,
    summit
  )

  result[!is.na(chromosome), ]
}


#' Extract fixed-width DNA windows from a chromosome
#' @param chromosome DNAString representing a single chromosome
#' @param starts Numeric vector of one-based start positions
#' @param width Positive integer window length
#' @return Character vector of DNA sequences in start order
extract_windows <- function(chromosome, starts, width) {
  if (!methods::is(chromosome, "DNAString") ||
      !whole(width, 1) ||
      !is.numeric(starts) ||
      anyNA(starts) ||
      any(!is.finite(starts) |
          starts != floor(starts) |
          starts < 1 |
          starts > length(chromosome) - width + 1)) {
    stop("Invalid extraction coordinates.")
  }

  as.character(
    Biostrings::Views(chromosome, start = starts, width = width)
  )
}


#' Check whether sequences contain only canonical DNA bases
#' @param x Character vector of DNA sequences
#' @return Logical vector indicating valid A, C, G, T sequences
valid_dna <- function(x) {
  !is.na(x) & grepl("^[ACGT]+$", x)
}


#' Count G and C bases in DNA sequences
#' @param x Character vector of DNA sequences
#' @return Integer vector of GC counts
gc_count <- function(x) {
  nchar(gsub("[AT]", "", x))
}


#' Sample disjoint GC-matched negatives on the same chromosome
#' @param chromosome DNAString representing a chromosome
#' @param positives Character vector of fixed-width canonical DNA sequences
#' @param excluded IRanges containing peaks and positive windows
#' @param width Positive integer window length
#' @param tolerance Maximum allowed difference in GC fraction
#' @param budget Maximum candidate multiplier per positive
#' @return Data frame with start and sequence columns in positive order
#' @details Uses the caller's random number generator
sample_negatives <- function(chromosome, positives, excluded, width, tolerance, budget) {
  n <- length(positives)

  if (!methods::is(chromosome, "DNAString") ||
      !methods::is(excluded, "IRanges") ||
      !is.character(positives) ||
      !n ||
      !whole(width, 1) ||
      !whole(budget, 1) ||
      !between(tolerance, 0, 1) ||
      !all(valid_dna(positives) & nchar(positives) == width)) {
    stop("Invalid negative sampling inputs.")
  }

  # Generate candidate windows on a randomly offset, non-overlapping grid
  offset <- sample.int(width, 1L)
  last <- length(chromosome) - width + 1L

  if (last < offset) {
    stop("Chromosome too short for negative grid.")
  }

  size <- (last - offset) %/% width + 1L

  starts <- offset + width * (
    sample.int(size, min(size, as.double(n) * budget)) - 1L
  )

  # Remove candidates overlapping excluded genomic regions
  starts <- starts[
    IRanges::countOverlaps(
      IRanges::IRanges(starts, width = width),
      excluded
    ) == 0L
  ]

  sequences <- extract_windows(chromosome, starts, width)

  keep <- valid_dna(sequences)
  starts <- starts[keep]
  sequences <- sequences[keep]

  # Group candidates by their number of G and C bases
  bins <- split(
    seq_along(sequences),
    factor(gc_count(sequences), levels = 0:width)
  )

  targets <- gc_count(positives)
  limit <- floor(tolerance * width + 1e-9)
  sizes <- lengths(bins)
  matching_order <- order(targets)

  # Assign one available candidate to each positive sequence
  match_bins <- function(nearest) {
    cursor <- rep(1L, width + 1L)
    chosen <- integer(n)

    for (i in matching_order) {
      target <- targets[i]

      eligible <- seq.int(
        max(0, target - limit),
        min(width, target + limit)
      ) + 1L

      available <- eligible[cursor[eligible] <= sizes[eligible]]

      if (!length(available)) {
        return(NULL)
      }

      bin <- if (nearest) {
        available[which.min(abs(available - 1L - target))]
      } else {
        available[1L]
      }

      chosen[i] <- bins[[bin]][cursor[bin]]
      cursor[bin] <- cursor[bin] + 1L
    }

    chosen
  }

  chosen <- match_bins(nearest = TRUE)

  # Fall back to the lowest feasible GC bin if nearest matching fails
  if (is.null(chosen)) {
    chosen <- match_bins(nearest = FALSE)
  }

  if (is.null(chosen)) {
    stop("GC matching exhausted the configured candidate pool.")
  }

  data.frame(
    start = starts[chosen],
    sequence = sequences[chosen]
  )
}


#' Build balanced chromosome-grouped positive and negative DNA windows
#' @param peaks Data frame returned by read_peaks()
#' @param fasta Local uncompressed FASTA containing primary chromosomes
#' @param cfg Project configuration list
#' @param index Optional FASTA index
#' @return Window data frame with one-based inclusive coordinates and source
prepare_sequences <- function(peaks, fasta, cfg, index = NULL) {
  if (!nrow(peaks)) {
    stop("No canonical peaks to process.")
  }

  if (!file.exists(fasta)) {
    stop("GRCh38 FASTA missing. See docs/data_sources.md.")
  }

  if (is.null(index)) {
    index <- Biostrings::fasta.index(fasta, seqtype = "DNA")
  }

  index$chromosome <- canonical_chromosome(
    sub("[[:space:]].*$", "", index$desc)
  )

  width <- cfg$positive$window_length
  groups <- split(peaks, peaks$chromosome)

  set.seed(cfg$seed)

  # Process each chromosome independently
  batches <- lapply(names(groups), function(chr) {
    group <- groups[[chr]]
    entry <- index[which(index$chromosome == chr), ]

    if (nrow(entry) != 1L) {
      stop("Missing or duplicate FASTA chromosome: ", chr)
    }

    genome <- Biostrings::readDNAStringSet(
      entry,
      use.names = FALSE
    )[[1L]]

    if (any(group$end > length(genome))) {
      stop("Peaks exceed reference chromosome: ", chr)
    }

    # Center positive windows on peak summits
    starts <- sort(unique(group$summit - width %/% 2L))

    starts <- starts[
      starts >= 1 &
        starts <= length(genome) - width + 1L
    ]

    sequences <- extract_windows(genome, starts, width)

    valid <- valid_dna(sequences)
    starts <- starts[valid]
    sequences <- sequences[valid]

    if (!length(starts)) {
      return(NULL)
    }

    # Exclude peaks and positive windows from negative sampling
    excluded <- IRanges::reduce(
      c(
        IRanges::IRanges(group$start, group$end),
        IRanges::IRanges(starts, width = width)
      )
    )

    negative <- tryCatch(
      sample_negatives(
        genome,
        sequences,
        excluded,
        width,
        cfg$negative$gc_tolerance,
        cfg$negative$candidates_per_positive
      ),
      error = function(e) {
        stop(chr, ": ", conditionMessage(e), call. = FALSE)
      }
    )

    pair_id <- paste(chr, starts, sep = "_")

    # Group overlapping positive windows for cross-validation
    cv_group <- paste(
      chr,
      cumsum(c(TRUE, diff(starts) >= width)),
      sep = ":"
    )

    # Construct consistently formatted sequence records
    make_rows <- function(start, sequence, label, source) {
      data.frame(
        sequence_id = paste(label, chr, start, sep = "_"),
        sequence,
        label,
        chromosome = chr,
        start,
        end = start + width - 1L,
        strand = ".",
        group = chr,
        source,
        pair_id,
        cv_group
      )
    }

    rbind(
      make_rows(
        starts,
        sequences,
        "positive",
        cfg$encode$peak_file
      ),
      make_rows(
        negative$start,
        negative$sequence,
        "negative",
        cfg$genome$assembly
      )
    )
  })

  data <- do.call(rbind, batches)

  validate_sequences(data, width)

  data
}


#' Validate prepared DNA windows and partition isolation
#' @param data Prepared window data frame, optionally containing a split column
#' @param width Expected DNA sequence length
#' @return Invisibly TRUE, or an error for invalid data
validate_sequences <- function(data, width) {
  fields <- c(
    "sequence_id", "sequence", "label", "chromosome",
    "start", "end", "strand", "group", "source"
  )

  # Check required columns and missing values
  if (!is.data.frame(data) ||
      !nrow(data) ||
      !all(fields %in% names(data)) ||
      anyNA(data[fields])) {
    stop("Missing window data or required fields.")
  }

  # Validate coordinates, DNA sequences, labels, and identifiers
  if (!whole(width, 1) ||
      !is.numeric(data$start) ||
      !is.numeric(data$end) ||
      any(!is.finite(data$start) |
          !is.finite(data$end) |
          data$start != floor(data$start) |
          data$start < 1 |
          data$end - data$start + 1 != width) ||
      any(!valid_dna(data$sequence) |
          nchar(data$sequence) != width) ||
      anyDuplicated(data$sequence_id) ||
      anyDuplicated(data[c("chromosome", "start", "end")]) ||
      any(!data$strand %in% c(".", "+", "-")) ||
      !all(data$chromosome %in% paste0("chr", c(1:22, "X", "Y"))) ||
      !all(data$group == data$chromosome) ||
      !all(data$label %in% c("positive", "negative"))) {
    stop("Invalid window values.")
  }

  # Require equal positive and negative counts within each chromosome
  by_group <- table(
    data$group,
    factor(data$label, levels = c("positive", "negative"))
  )

  if (any(by_group[, 1L] != by_group[, 2L])) {
    stop("Unequal class counts within group.")
  }

  # Check that negative windows do not overlap each other or positives
  for (chr in unique(data$chromosome)) {
    rows <- data[data$chromosome == chr, ]

    negative <- rows[rows$label == "negative", ]
    positive <- rows[rows$label == "positive", ]

    nr <- IRanges::IRanges(negative$start, negative$end)
    pr <- IRanges::IRanges(positive$start, positive$end)

    if (any(IRanges::countOverlaps(nr, nr) != 1L) ||
        any(IRanges::countOverlaps(nr, pr) != 0L)) {
      stop("Overlapping negative regions.")
    }
  }

  # Prevent chromosomes from appearing in both train and test partitions
  if ("split" %in% names(data) &&
      (anyNA(data$split) ||
       !setequal(data$split, c("train", "test")) ||
       anyDuplicated(unique(data[c("group", "split")])$group))) {
    stop("Invalid partition membership or group leakage.")
  }

  invisible(TRUE)
}


#' Assign chromosome groups to training and testing partitions
#' @param data Prepared window data frame
#' @param cfg Project configuration list
#' @return Input data with an added train/test split column
assign_splits <- function(data, cfg) {
  validate_sequences(data, cfg$positive$window_length)

  sizes <- table(data$group)

  if (length(sizes) < 2L) {
    stop("Splitting requires at least two chromosome groups.")
  }

  target <- cfg$split$train * sum(sizes)

  set.seed(cfg$seed)
  best_error <- Inf

  # Search randomized chromosome assignments for a close training proportion
  for (i in seq_len(256L)) {
    groups <- sample(names(sizes))

    errors <- abs(
      head(cumsum(sizes[groups]), -1L) - target
    )

    best <- which.min(errors)

    if (errors[best] < best_error) {
      best_error <- errors[best]
      training <- groups[seq_len(best)]
    }
  }

  # Assign all windows from each chromosome to the same partition
  data$split <- ifelse(
    data$group %in% training,
    "train",
    "test"
  )

  validate_sequences(data, cfg$positive$window_length)

  data
}
