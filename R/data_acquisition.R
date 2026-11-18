
#' Verify a local file using its expected size and MD5 checksum
#' @param path Existing file path
#' @param md5 Expected MD5 digest, or NULL to accept the observed digest
#' @param bytes Expected file size in bytes, or NULL to skip the size check
#' @return Observed MD5 digest, invisibly
verify_file <- function(path, md5 = NULL, bytes = NULL) {
  if (!file.exists(path) || file.info(path)$isdir) {
    stop("Missing file: ", path)
  }

  digest <- unname(tools::md5sum(path))

  if (is.na(digest) ||
      (!is.null(md5) && !identical(digest, tolower(md5))) ||
      (!is.null(bytes) && file.size(path) != bytes)) {
    stop("Integrity check failed: ", path)
  }

  invisible(digest)
}


#' Download a file and validate it before moving it to its destination
#' @param url HTTPS download URL
#' @param path Local destination path
#' @param md5,bytes Optional integrity checks passed to verify_file()
#' @param check Optional validation function applied before publishing
#' @return Observed MD5 digest, with existing valid files reused
download_input <- function(url, path, md5 = NULL, bytes = NULL, check = NULL) {
  if (!grepl("^https://", url)) {
    stop("Expected an HTTPS URL.")
  }

  # Reuse an existing file only after validation
  if (file.exists(path)) {
    digest <- verify_file(path, md5, bytes)

    if (!is.null(check)) {
      check(path)
    }

    return(digest)
  }

  # Download to a temporary file in the destination directory
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  temporary <- tempfile(
    tmpdir = dirname(path),
    fileext = paste0(".", tools::file_ext(path))
  )
  on.exit(unlink(temporary))

  status <- utils::download.file(
    url, temporary,
    mode = "wb",
    method = "libcurl",
    quiet = TRUE
  )

  if (status != 0L) {
    stop("Download failed: ", url)
  }

  # Publish only after all integrity checks pass
  digest <- verify_file(temporary, md5, bytes)

  if (!is.null(check)) {
    check(temporary)
  }

  if (!file.rename(temporary, path)) {
    stop("Cannot publish: ", path)
  }

  digest
}


#' Validate ENCODE experiment and peak file metadata
#' @param experiment,file Metadata lists parsed from ENCODE JSON
#' @param cfg Project configuration list
#' @return Validated ENCODE download URL
encode_peak_url <- function(experiment, file, cfg) {
  expected <- list(
    accession = cfg$encode$peak_file,
    assembly = cfg$genome$assembly,
    dataset = paste0("/experiments/", cfg$encode$experiment, "/"),
    status = "released",
    file_format = "bed",
    file_format_type = "narrowPeak",
    output_type = "optimal IDR thresholded peaks",
    preferred_default = TRUE,
    md5sum = cfg$encode$md5
  )

  # Require the expected experiment, cell line, target, and file metadata
  if (!identical(experiment$accession, cfg$encode$experiment) ||
      !identical(experiment$status, "released") ||
      !identical(experiment$assay_title, "TF ChIP-seq") ||
      !identical(experiment$biosample_ontology$term_name, "K562") ||
      !identical(experiment$target$label, "CTCF") ||
      !identical(experiment$target$organism$scientific_name, "Homo sapiens") ||
      !all(vapply(
        names(expected),
        function(key) identical(file[[key]], expected[[key]]),
        logical(1)
      )) ||
      !isTRUE(file$file_size == cfg$encode$bytes) ||
      !identical(
        file$href,
        sprintf(
          "/files/%s/@@download/%s.bed.gz",
          cfg$encode$peak_file,
          cfg$encode$peak_file
        )
      )) {
    stop("ENCODE metadata disagree with the pinned experiment/file configuration.")
  }

  paste0("https://www.encodeproject.org", file$href)
}


#' Read and validate a JASPAR position frequency matrix (PFM)
#' @param path Local JASPAR-format file
#' @param motif_id Expected versioned motif identifier
#' @param width Expected number of motif positions
#' @return Numeric matrix with A, C, G, T rows and motif-position columns
read_pfm <- function(path, motif_id, width) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines)]

  bases <- c("A", "C", "G", "T")

  # Validate the motif header and nucleotide count rows
  if (length(lines) != 5L ||
      !identical(
        strsplit(lines[1L], "[[:space:]]+")[[1L]][1L],
        paste0(">", motif_id)
      ) ||
      !all(grepl("^[ACGT][[:space:]]*\\[[[:space:]0-9]+\\]$", lines[-1L]))) {
    stop("Unexpected JASPAR header or PFM rows.")
  }

  row_ids <- substr(lines[-1L], 1, 1)

  counts <- strsplit(
    trimws(sub("\\]$", "", sub("^[^\\[]*\\[", "", lines[-1L]))),
    "\\s+"
  )

  if (!setequal(row_ids, bases) || !all(lengths(counts) == width)) {
    stop("Unexpected PFM alphabet or width.")
  }

  # Convert counts into a matrix with a fixed nucleotide row order
  pfm <- matrix(
    as.numeric(unlist(counts)),
    nrow = 4L,
    byrow = TRUE,
    dimnames = list(row_ids, NULL)
  )[bases, , drop = FALSE]

  if (any(!is.finite(pfm)) || any(colSums(pfm) <= 0)) {
    stop("Invalid PFM counts.")
  }

  pfm
}


#' Decompress a gzip FASTA archive in fixed-size blocks
#' @param archive Path to the compressed archive
#' @param path Destination for the decompressed FASTA
#' @return Output path, invisibly
unpack_fasta <- function(archive, path) {
  if (file.exists(path)) {
    stop("Refusing to replace existing FASTA: ", path)
  }

  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary))

  # Stream 1 MiB blocks to avoid loading the entire genome into memory
  local({
    input <- gzfile(archive, "rb")
    on.exit(close(input))

    output <- file(temporary, "wb")
    on.exit(close(output), add = TRUE)

    repeat {
      block <- readBin(input, "raw", 1024L * 1024L)

      if (!length(block)) {
        break
      }

      writeBin(block, output)
    }
  })

  if (!file.rename(temporary, path)) {
    stop("Cannot publish decompressed FASTA.")
  }

  invisible(path)
}


#' Record file provenance without duplicating existing records
#' @param path Destination TSV file
#' @param accession Source accession identifier
#' @param url Source download URL
#' @param file Local file path
#' @param md5 Observed MD5 checksum
#' @return Provenance file path, invisibly
write_provenance <- function(path, accession, url, file, md5) {
  previous <- if (file.exists(path)) {
    utils::read.delim(path, colClasses = "character")
  } else {
    NULL
  }

  current <- data.frame(
    accession,
    url,
    file,
    md5,
    bytes = file.size(file),
    first_verified_utc = format(
      Sys.time(),
      "%Y-%m-%dT%H:%M:%SZ",
      tz = "UTC"
    )
  )

  # Skip records that already have the same source and checksum
  if (!is.null(previous)) {
    exists <- previous$accession == accession &
      previous$url == url &
      previous$file == file &
      previous$md5 == md5

    if (any(exists)) {
      return(invisible(path))
    }
  }

  utils::write.table(
    rbind(previous, current),
    path,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  invisible(path)
}
