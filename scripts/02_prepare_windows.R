source("R/data_processing.R")
source("R/data_acquisition.R")
source("R/genome_validation.R")
source("R/cross_validation.R")

# load project config
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))

# verify raw encode peak bed file integrity using checksum and size
path <- file.path(cfg$paths$raw, paste0(cfg$encode$peak_file, ".bed.gz"))
verify_file(path, cfg$encode$md5, cfg$encode$bytes)

# check that reference grch38 fasta file exists
if (!file.exists(cfg$genome$fasta)) stop("GRCh38 FASTA missing. See doc/reproducible_result.md.")

# verify genome fasta file and retrieve its md5 checksum
genome_md5 <- verify_file(cfg$genome$fasta, cfg$genome$md5)

# check previous provenance manifest records against current fasta details
manifest <- file.path(cfg$paths$reference, "provenance.tsv")
previous <- if (file.exists(manifest)) read.delim(manifest, colClasses = "character")
known <- !is.null(previous) && any(previous$accession == cfg$genome$assembly &
  previous$file == cfg$genome$fasta & previous$md5 == genome_md5 &
  previous$url == cfg$genome$url)

# require verified md5 and url if manual fasta lacks known provenance
if (!known && is.null(cfg$genome$md5)) {
  stop("For a manually supplied FASTA, configure its independently verified MD5 and source URL.")
}

# update provenance manifest with current genome metadata
write_provenance(manifest, cfg$genome$assembly, cfg$genome$url, cfg$genome$fasta, genome_md5)

# read peaks and prepare hg38 sequence windows
peaks <- read_peaks(path)
data <- prepare_hg38_sequences(peaks, cfg$genome$fasta, cfg)

# validate sequence pairs and audit peak exclusion rules
validate_pairs(data, cfg)
audit_peak_exclusion(data, peaks, cfg)

# attach input provenance attributes to prepared data frame
attr(data, "input_provenance") <- list(assembly = cfg$genome$assembly, fasta_md5 = genome_md5,
  peak_file = cfg$encode$peak_file, peak_md5 = cfg$encode$md5, fasta_url = cfg$genome$url)

# save processed windows dataset to output directory
dir.create(cfg$paths$processed, recursive = TRUE, showWarnings = FALSE)
saveRDS(data, file.path(cfg$paths$processed, "windows.rds"))

# display frequency table of data labels
print(table(data$label))
