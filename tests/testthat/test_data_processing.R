
# Test narrowPeak coordinate conversion and summit validation
test_that("narrowPeak offsets become inclusive summits with midpoint fallback", {
  f <- tempfile()
  writeLines(c(
    "1\t0\t5\t.\t0\t.\t1\t-1\t-1\t4",
    "chr2\t3\t7\t.\t0\t.\t1\t-1\t-1\t-1"
  ), f)

  peaks <- read_peaks(f)
  expect_equal(peaks$chromosome, c("chr1", "chr2"))
  expect_equal(peaks$start, c(1, 4))
  expect_equal(peaks$summit, c(5, 5))

  writeLines("chr1\t0\t5\t.\t0\t.\t1\t-1\t-1\t5", f)
  expect_warning(edge <- read_peaks(f), "using midpoints")
  expect_equal(edge$summit, 3)

  writeLines("chr1\t0\t5\t.\t0\t.\t1\t-1\t-1\t6", f)
  expect_error(read_peaks(f), "summit offsets")
})


# Test DNA extraction boundaries and invalid coordinates
test_that("extraction includes both boundaries and validates coordinates", {
  genome <- Biostrings::DNAString("AACGTT")

  expect_equal(extract_windows(genome, c(1, 4), 3), c("AAC", "GTT"))
  expect_length(extract_windows(genome, numeric(), 3), 0)
  expect_error(extract_windows(genome, 0, 3), "coordinates")
  expect_error(extract_windows(genome, 5, 3), "coordinates")
  expect_error(extract_windows(genome, 1.1, 3), "coordinates")
})


# Test reproducible negative sampling, GC matching, and chromosome isolation
test_that("negative sampling and chromosome splits are reproducible and isolated", {
  fixture <- fixture_inputs(tempfile())
  cfg <- fixture$cfg
  peaks <- read_peaks(fixture$bed)
  windows <- prepare_sequences(peaks, cfg$genome$fasta, cfg)

  expect_equal(windows, prepare_sequences(peaks, cfg$genome$fasta, cfg))
  expect_equal(nrow(windows), 20L)
  expect_true(all(nchar(windows$sequence) == 21L))

  positive <- subset(windows, label == "positive")
  negative <- subset(windows, label == "negative")

  expect_true(all(
    abs(gc_count(positive$sequence) - gc_count(negative$sequence)) / 21 <= 0.1
  ))
  expect_true(all(negative$end < peaks$start | negative$start > peaks$end))

  split <- assign_splits(windows, cfg)
  expect_equal(split, assign_splits(windows, cfg))
  expect_equal(mean(split$split == "train"), 0.8)
  expect_length(intersect(
    split$group[split$split == "train"],
    split$group[split$split == "test"]
  ), 0)
  expect_equal(
    unname(table(split$split, split$label)[, 1]),
    unname(table(split$split, split$label)[, 2])
  )

  split$split[1] <- ifelse(split$split[1] == "train", "test", "train")
  expect_error(validate_sequences(split, 21), "leakage")

  windows$sequence[1] <- paste0("N", substring(windows$sequence[1], 2))
  expect_error(validate_sequences(windows, 21), "Invalid window")
})


# Test PFM parsing, MD5 validation, and gzip extraction
test_that("PFM format, checksum and archive extraction are validated", {
  f <- tempfile()
  lines <- c(
    ">TEST Example", "A [ 2 1 ]", "C [ 0 0 ]",
    "G [ 0 1 ]", "T [ 1 0 ]"
  )
  writeLines(lines, f)

  expect_equal(
    unname(read_pfm(f, "TEST", 2)),
    matrix(c(2, 0, 0, 1, 1, 0, 1, 0), 4)
  )
  expect_error(read_pfm(f, "TEST", 3), "width")
  expect_error(verify_file(f, "bad"), "Integrity")

  archive <- tempfile(fileext = ".gz")
  con <- gzfile(archive, "wt")
  writeLines(lines, con)
  close(con)

  out <- tempfile()
  unpack_fasta(archive, out)
  expect_equal(readLines(out), lines)
})
