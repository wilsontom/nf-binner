#!/usr/bin/env bash
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
test_dir="$(mktemp -d)"
trap 'rm -rf -- "$test_dir"' EXIT

fixture="$(Rscript --vanilla -e '
  file <- system.file("example-data/1.mzML.gz", package = "binneR", mustWork = TRUE)
  cat(file)
')"
mkdir -p "$test_dir/dual polarity" "$test_dir/second"
cp "$fixture" "$test_dir/dual polarity/sample A.mzML.gz"
gzip -dc "$fixture" > "$test_dir/dual polarity/sample B.mzML"
cp "$fixture" "$test_dir/second/sample C.mzML.gz"
printf 'fileName,class,name\nsample B.mzML,QC,007\nsample A.mzML.gz,Sample,008\n' > "$test_dir/sample info.csv"

cd "$test_dir"
printf "trace.fields = 'memory'\n" > trace.config
NXF_OFFLINE=true nextflow run "$project_dir" -profile local -ansi-log false \
  --input "$test_dir/dual polarity,$test_dir/second" -output-dir "$test_dir/auto"
NXF_OFFLINE=true nextflow run "$project_dir" -profile local -ansi-log false \
  -c trace.config -with-trace manual-trace.tsv \
  --input "$test_dir/dual polarity" --sample_info "$test_dir/sample info.csv" \
  --scans 5:13 --class_column class --bin_dp 3 --memory '512 MB' \
  -output-dir "$test_dir/manual"

Rscript --vanilla - <<'RSCRIPT'
stopifnot(identical(read.delim("manual-trace.tsv")$memory, "512 MB"))

check_dataset <- function(directory, files, scans) {
  stopifnot(identical(list.files(directory), c("binanalysis.rds", "binned_intensities.csv")))
  result <- readRDS(file.path(directory, "binanalysis.rds"))
  output <- read.csv(file.path(directory, "binned_intensities.csv"), check.names = FALSE)
  info <- binneR::sampleInfo(result)
  stopifnot(identical(info$fileName, files), identical(output$fileName, files))
  mass <- binneR::accurateData(result)
  stopifnot(nrow(mass) > 0, identical(sort(unique(mass$polarity)), c("n", "p")))
  stopifnot(identical(binneR::scans(result), scans))
  expected <- do.call(cbind, unname(binneR::binnedData(result)))
  stopifnot(isTRUE(all.equal(as.matrix(output[-1]), as.matrix(expected))))
  invisible(info)
}

check_dataset("auto/dual polarity", c("sample A.mzML.gz", "sample B.mzML"), 5:13)
check_dataset("auto/second", "sample C.mzML.gz", 5:13)
manual <- check_dataset("manual/dual polarity", c("sample B.mzML", "sample A.mzML.gz"), 5:13)
stopifnot(identical(manual$name, c("007", "008")), identical(manual$class, c("QC", "Sample")))
RSCRIPT
