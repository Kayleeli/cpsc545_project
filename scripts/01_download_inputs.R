
# load configuration
source("R/data_processing.R")
source("R/data_acquisition.R")

cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--download-genome")) {
  stop("Usage: 01_download_inputs.R [--download-genome]")
}
options(timeout = max(1000, getOption("timeout")))

# set up reference directory
dir.create(cfg$paths$reference, recursive = TRUE, showWarnings = FALSE)
manifest <- file.path(cfg$paths$reference, "provenance.tsv")

# download jaspar motif
pfm <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
digest <- download_input(cfg$jaspar$url, pfm, cfg$jaspar$md5, check = function(path) {
  read_pfm(path, cfg$jaspar$motif_id, cfg$motif_length)
})
write_provenance(manifest, cfg$jaspar$motif_id, cfg$jaspar$url, pfm, digest)

# download encode metadata
read_encode <- function(kind, id, pattern) {
  if (length(id) != 1L || !grepl(pattern, id)) stop("Invalid ENCODE accession: ", id)

  path <- file.path(cfg$paths$raw, paste0(id, ".json"))
  url <- sprintf("https://www.encodeproject.org/%s/%s/?format=json", kind, id)
  digest <- download_input(url, path, check = jsonlite::fromJSON)

  write_provenance(manifest, id, url, path, digest)
  jsonlite::fromJSON(path)
}

experiment <- read_encode("experiments", cfg$encode$experiment, "^ENCSR[A-Z0-9]+$")
file <- read_encode("files", cfg$encode$peak_file, "^ENCFF[A-Z0-9]+$")

# download encode peaks
url <- encode_peak_url(experiment, file, cfg)
path <- file.path(cfg$paths$raw, paste0(cfg$encode$peak_file, ".bed.gz"))
digest <- download_input(url, path, cfg$encode$md5, cfg$encode$bytes, check = read_peaks)
write_provenance(manifest, cfg$encode$peak_file, url, path, digest)
cat("Verified ENCODE peaks and JASPAR reference.\n")

# download grch38 if requested
if (identical(args, "--download-genome")) {
  if (file.exists(cfg$genome$fasta)) {
    stop("Configured FASTA already exists. Verify its provenance before reuse.")
  }

  if (!is.character(cfg$genome$archive_md5) ||
      length(cfg$genome$archive_md5) != 1L ||
      !grepl("^[a-fA-F0-9]{32}$", cfg$genome$archive_md5)) {
    stop("Set genome.archive_md5 to the independently verified upstream archive checksum.")
  }

  archive <- paste0(cfg$genome$fasta, ".gz")
  digest <- download_input(cfg$genome$url, archive, cfg$genome$archive_md5)
  unpack_fasta(archive, cfg$genome$fasta)
  digest <- verify_file(cfg$genome$fasta, cfg$genome$md5)

  write_provenance(manifest, cfg$genome$assembly, cfg$genome$url, archive, verify_file(archive))
  write_provenance(manifest, cfg$genome$assembly, cfg$genome$url, cfg$genome$fasta, digest)
}

# check for missing fasta
if (!file.exists(cfg$genome$fasta)) {
  cat("Supply a verified GRCh38 FASTA or rerun with --download-genome.\n")
}
