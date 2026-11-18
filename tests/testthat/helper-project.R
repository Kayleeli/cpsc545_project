source("../../R/data_processing.R")
source("../../R/data_acquisition.R")


#' Create synthetic genomic inputs for offline testing
#' @param directory Directory for storing the generated test files
#' @return List containing the modified configuration and synthetic BED file path
fixture_inputs <- function(directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)

  # Load the project configuration and override settings for testing
  cfg <- read_config("../../config/config.yaml")

  cfg$positive$window_length <- 21L
  cfg$negative$gc_tolerance <- 0.1
  cfg$genome$fasta <- file.path(directory, "synthetic.fa")
  cfg$encode$peak_file <- "SYNTHETIC_FIXTURE"

  # Create 10 synthetic chromosomes with 1,000 bases each
  chromosomes <- paste0("chr", 1:10)
  genome <- paste(rep("ACGT", 250), collapse = "")

  # Write chromosome names and DNA sequences in FASTA format
  writeLines(
    as.vector(rbind(paste0(">", chromosomes), genome)),
    cfg$genome$fasta
  )

  # Create one synthetic narrowPeak record per chromosome
  bed <- file.path(directory, "synthetic.bed")

  write.table(
    data.frame(
      chromosomes,
      98, 104, ".", 0, ".", 1, -1, -1, 3
    ),
    bed,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  # Return the configuration and BED path for use in tests
  list(cfg = cfg, bed = bed)
}
