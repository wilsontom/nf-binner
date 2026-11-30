tryCatch(
  loadNamespace("binneR"),
  error = function(error) {
    stop(
      "Could not load binneR in the task's R environment.\n",
      "R home: ", R.home(), "\n",
      "R library paths: ", paste(.libPaths(), collapse = ", "), "\n",
      conditionMessage(error),
      call. = FALSE
    )
  }
)

cpus <- as.integer(commandArgs(trailingOnly = TRUE)[[1]])
if (cpus > 1L) {
  # Forked workers share the R temp directory used by binneR for file headers.
  if (!future::supportsMulticore()) {
    stop("This R environment does not support forked workers. Use --cpus 1.", call. = FALSE)
  }
  dir.create(file.path(tempdir(), "binneR-headers"), showWarnings = FALSE)
  future::plan(future::multicore, workers = cpus)
} else {
  future::plan(future::sequential)
}

class_column <- Sys.getenv("BINNER_CLASS_COLUMN")
scan_range <- Sys.getenv("BINNER_SCAN_RANGE")
manual_scans <- scan_range != "auto"
group_by_class <- class_column != "none"
threshold <- suppressWarnings(as.numeric(Sys.getenv("BINNER_INFUSION_THRESHOLD")))
dp <- suppressWarnings(as.numeric(Sys.getenv("BINNER_DECIMAL_PLACES")))

if (is.na(dp) || !dp %in% 0:5) {
  stop("--bin_dp must be an integer from 0 to 5.", call. = FALSE)
}
if (is.na(threshold) || threshold <= 0 || threshold >= 1) {
  stop("--infusion_threshold must be between 0 and 1, exclusive.", call. = FALSE)
}
if (manual_scans && !grepl("^[1-9][0-9]*:[1-9][0-9]*$", scan_range)) {
  stop("--scans must be an inclusive scan range, for example 5:13.", call. = FALSE)
}

files <- list.files("spectra", full.names = TRUE, all.files = TRUE, no.. = TRUE)
if (!length(files)) {
  stop("No spectra were staged.", call. = FALSE)
}
metadata <- list.files("metadata", full.names = TRUE, all.files = TRUE, no.. = TRUE)
if (length(metadata)) {
  columns <- names(read.csv(metadata[[1]], nrows = 0L, check.names = FALSE))
  text_columns <- intersect(c("fileName", "name", "class", class_column[group_by_class]), columns)
  info <- read.csv(
    metadata[[1]], colClasses = setNames(rep("character", length(text_columns)), text_columns),
    check.names = FALSE, na.strings = ""
  )
  if (!nrow(info) || anyDuplicated(names(info)) || !"fileName" %in% names(info)) {
    stop("The sample CSV needs a fileName column, unique column names and at least one sample.", call. = FALSE)
  }
  if (anyNA(info$fileName) || any(!nzchar(trimws(info$fileName))) || anyDuplicated(info$fileName)) {
    stop("The fileName column must contain unique, nonempty filenames.", call. = FALSE)
  }
  indices <- match(info$fileName, basename(files))
  if (anyNA(indices)) {
    stop("Sample files were not found: ", paste(info$fileName[is.na(indices)], collapse = ", "), call. = FALSE)
  }
  files <- files[indices]
} else {
  columns <- character()
  info <- data.frame(fileName = basename(files))
}

stems <- sub("\\.(mzml|mzxml)(\\.gz)?$", "", info$fileName, ignore.case = TRUE)
if (anyDuplicated(stems)) {
  stop("Sample filenames must have unique stems after removing MS file extensions.", call. = FALSE)
}

defaults <- list(
  fileOrder = match(info$fileName, sort(info$fileName)),
  injOrder = seq_along(files),
  batch = 1L,
  block = 1L,
  name = stems,
  class = "Unknown"
)
for (column in setdiff(names(defaults), names(info))) {
  info[[column]] <- defaults[[column]]
}
if (group_by_class) {
  reserved <- c("idx", "fileName", "polarity", "scan", "seqNum", "mz", "bin", "intensity", "purity", "centrality")
  if (!class_column %in% columns || class_column %in% reserved) {
    stop("--class_column must name a grouping column from the sample CSV.", call. = FALSE)
  }
  if (anyNA(info[[class_column]]) || any(!nzchar(trimws(info[[class_column]])))) {
    stop("The grouping column must have a value for every sample.", call. = FALSE)
  }
}

if (manual_scans) {
  bounds <- suppressWarnings(as.integer(strsplit(scan_range, ":", fixed = TRUE)[[1]]))
  if (anyNA(bounds) || bounds[1] >= bounds[2]) {
    stop("--scans must specify at least two scans in increasing order.", call. = FALSE)
  }
}

# binneR numbers scans within each polarity and scan filter.
series_lengths <- vapply(files, function(spectrum) {
  ms <- mzR::openMSfile(spectrum, backend = "pwiz")
  header <- tryCatch(mzR::header(ms), finally = mzR::close(ms))
  if (!nrow(header) || anyNA(header$msLevel) || any(header$msLevel != 1L) ||
      anyNA(header$polarity) || any(!header$polarity %in% c(0L, 1L))) {
    stop("Expected MS1 spectra with known ion polarity in ", basename(spectrum), ".", call. = FALSE)
  }
  series <- interaction(header$polarity, addNA(factor(header$filterString)), drop = TRUE)
  min(table(series))
}, integer(1), USE.NAMES = FALSE)

if (!manual_scans) {
  detected <- tryCatch(
    binneR::detectInfusionScans(files, thresh = threshold),
    error = function(error) {
      stop("Infusion detection failed. Check the total ion current or set --scans. ",
           conditionMessage(error), call. = FALSE)
    }
  )
  bounds <- range(detected)
  if (bounds[1] >= bounds[2]) {
    stop("Infusion detection returned fewer than two scans. Set --scans or adjust --infusion_threshold.", call. = FALSE)
  }
}
if (any(series_lengths < bounds[2])) {
  stop("The scan range exceeds an acquisition series in: ",
       paste(basename(files[series_lengths < bounds[2]]), collapse = ", "), call. = FALSE)
}

scans <- seq.int(bounds[1], bounds[2])
parameters <- binneR::binParameters(scans = scans, cls = class_column[group_by_class])
options(binner_dp = dp)
Sys.setenv(BINNER_DP = dp)
analysis <- binneR::binneRlyse(files, tibble::as_tibble(info), parameters)
matrices <- binneR::binnedData(analysis)
accurate <- binneR::accurateData(analysis)
if (!length(matrices) || !all(names(matrices) %in% c("p", "n"))) {
  stop("binneR did not return any supported polarity matrices.", call. = FALSE)
}
if (!setequal(accurate$idx, seq_len(nrow(info)))) {
  missing <- setdiff(seq_len(nrow(info)), accurate$idx)
  stop("No bins survived in: ", paste(info$fileName[missing], collapse = ", "), call. = FALSE)
}

intensities <- lapply(names(matrices), function(polarity) {
  # binneR's wide matrices drop the identifiers after spreading rows by numeric idx.
  indices <- sort(unique(accurate$idx[accurate$polarity == polarity]))
  matrix <- matrices[[polarity]]
  stopifnot(length(indices) == nrow(matrix))
  matrix[match(seq_len(nrow(info)), indices), , drop = FALSE]
})
combined <- do.call(cbind, c(list(data.frame(fileName = info$fileName)), intensities))
write.csv(combined, "binned_intensities.csv", row.names = FALSE)
saveRDS(analysis, "binanalysis.rds")
