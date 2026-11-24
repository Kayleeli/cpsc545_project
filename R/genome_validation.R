# expected lengths of the 24 primary hg38 chromosomes
# from https://hgdownload.soe.ucsc.edu/goldenpath/hg38/bigzips/hg38.chrom.sizes
HG38_PRIMARY_LENGTHS <- c(
  chr1 = 248956422, chr2 = 242193529, chr3 = 198295559,
  chr4 = 190214555, chr5 = 181538259, chr6 = 170805979,
  chr7 = 159345973, chr8 = 145138636, chr9 = 138394717,
  chr10 = 133797422, chr11 = 135086622, chr12 = 133275309,
  chr13 = 114364328, chr14 = 107043718, chr15 = 101991189,
  chr16 = 90338345, chr17 = 83257441, chr18 = 80373285,
  chr19 = 58617616, chr20 = 64444167, chr21 = 46709983,
  chr22 = 50818468, chrX = 156040895, chrY = 57227415
)

#' check canonical hg38 records and peak bounds in a fasta index
#' @param index data frame returned by biostrings::fasta.index()
#' @param peaks data frame returned by read_peaks()
#' @return invisibly true on success
validate_hg38_index <- function(index, peaks) {
  chromosomes <- canonical_chromosome(sub("[[:space:]].*$", "", index$desc))
  primary <- !is.na(chromosomes)
  expected <- HG38_PRIMARY_LENGTHS[chromosomes[primary]]

  # verify primary chromosome names and lengths match hg38 reference
  if (anyDuplicated(chromosomes[primary]) || !setequal(names(expected), names(HG38_PRIMARY_LENGTHS)) ||
      !all(index$seqlength[primary] == expected)) {
    stop("FASTA primary chromosome names or lengths disagree with UCSC hg38.")
  }
  limits <- unname(HG38_PRIMARY_LENGTHS[peaks$chromosome])

  # verify peak coordinates fall within chromosome boundaries
  if (!length(limits) || anyNA(limits) || any(peaks$start < 1L | peaks$end > limits)) {
    stop("Peaks do not fit within GRCh38 primary chromosome bounds.")
  }
  invisible(TRUE)
}

#' audit extracted windows against the full peak exclusion set
#' @param windows prepared paired genomic windows
#' @param peaks canonical encode peak intervals
#' @param cfg project configuration list
#' @return invisibly true on success
audit_peak_exclusion <- function(windows, peaks, cfg) {
  for (chr in unique(windows$chromosome)) {
    negative <- windows[windows$chromosome == chr & windows$label == "negative", ]
    intervals <- peaks[peaks$chromosome == chr, ]
    query <- IRanges::IRanges(negative$start, negative$end)
    subject <- IRanges::IRanges(intervals$start, intervals$end)

    # check that negative windows do not overlap any encode peaks
    if (any(IRanges::countOverlaps(query, subject) != 0L)) stop("Negative overlaps an ENCODE peak: ", chr)
  }
  invisible(TRUE)
}

#' stream primary fasta records to caller-supplied temporary shard paths
#' @param fasta verified uncompressed fasta path
#' @param shards named character vector mapping primary chromosomes to new paths
#' @param batch number of input lines per bounded read
#' @return paths created, invisibly. the caller owns cleanup
shard_primary_fasta <- function(fasta, shards, batch = 100000L) {

  # validate fasta sharding parameters and paths
  if (!whole(batch, 1L) || !length(shards) || anyDuplicated(names(shards)) ||
      anyDuplicated(shards) || any(file.exists(shards))) stop("Invalid FASTA shard paths or batch.")
  input <- file(fasta, "rb")
  on.exit(close(input))
  current <- NA_character_
  seen <- character()
  repeat {
    lines <- readLines(input, n = batch, warn = FALSE)
    if (!length(lines)) break
    headers <- which(startsWith(lines, ">"))
    starts <- sort(unique(c(1L, headers)))
    ends <- c(starts[-1L] - 1L, length(lines))
    for (i in seq_along(starts)) {
      start <- starts[i]
      if (startsWith(lines[start], ">")) {
        name <- sub("[[:space:]].*$", "", substring(lines[start], 2L))
        current <- canonical_chromosome(name)
        if (!current %in% names(shards)) current <- NA_character_
        if (!is.na(current)) {

          # verify chromosome records are not duplicated in fasta
          if (current %in% seen) stop("Duplicate FASTA chromosome: ", current)
          seen <- c(seen, current)
        }
      }
      if (!is.na(current)) {
        output <- file(shards[[current]], "ab")
        tryCatch(writeLines(lines[seq.int(start, ends[i])], output, useBytes = TRUE),
                 finally = close(output))
      }
    }
  }

  # ensure all required primary chromosomes are present in fasta
  if (!setequal(seen, names(shards))) stop("FASTA lacks one or more required primary chromosomes.")
  invisible(shards)
}

#' prepare audited windows, keeping biostrings file offsets within a chromosome
#' @param peaks canonical peak data frame
#' @param fasta verified uncompressed hg38 fasta path
#' @param cfg project configuration list
#' @return prepared sequence data frame. temporary primary records are removed on exit
prepare_hg38_sequences <- function(peaks, fasta, cfg) {
  chromosomes <- names(HG38_PRIMARY_LENGTHS)
  shards <- setNames(tempfile(pattern = paste0("hg38-", chromosomes, "-"), fileext = ".fa",
                             tmpdir = dirname(fasta)), chromosomes)
  on.exit(unlink(shards))

  # shard large fasta files on windows platforms to handle limits
  if (.Platform$OS.type == "windows" && file.size(fasta) > .Machine$integer.max) {
    message("Reading the verified FASTA as temporary primary chromosome records.")
    shard_primary_fasta(fasta, shards)
    index <- Biostrings::fasta.index(shards, seqtype = "DNA")
  } else {
    index <- Biostrings::fasta.index(fasta, seqtype = "DNA")
  }
  validate_hg38_index(index, peaks)
  prepare_sequences(peaks, fasta, cfg, index)
}
