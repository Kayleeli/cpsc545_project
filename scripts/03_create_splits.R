source("R/data_processing.R")

# load project config
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))

# assign dataset splits using config
data <- assign_splits(readRDS(file.path(cfg$paths$processed, "windows.rds")), cfg)

# create output directory for data split
dir.create(cfg$paths$splits, recursive = TRUE, showWarnings = FALSE)

# split dataset into train and test partitions preserving provenance
partitions <- setNames(lapply(c("train", "test"), function(partition) {
  rows <- data[data$split == partition, ]
  attr(rows, "input_provenance") <- attr(data, "input_provenance")
  rows
}), c("train", "test"))

# verify existing splits match current partitions
for (partition in names(partitions)) {
  path <- file.path(cfg$paths$splits, paste0(partition, ".rds"))
  if (file.exists(path) && !identical(readRDS(path), partitions[[partition]])) {
    stop("Existing split differs: ", path, ". Audit the old split and use a new output directory.")
  }
}

# save partitions to disk
for (partition in names(partitions)) {
  path <- file.path(cfg$paths$splits, paste0(partition, ".rds"))
  if (!file.exists(path)) saveRDS(partitions[[partition]], path)
}

# write membership metadata tsv excluding sequence strings
fields <- setdiff(names(data), "sequence")
write.table(data[fields], file.path(cfg$paths$splits, "membership.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# print split and label distribution table
print(table(data$split, data$label))

# report achieved training fraction
cat(sprintf("Achieved training fraction %.4f\n", mean(data$split == "train")))
