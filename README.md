# nf-binner

[![CI](https://github.com/wilsontom/nf-binner/actions/workflows/ci.yml/badge.svg)](https://github.com/wilsontom/nf-binner/actions/workflows/ci.yml) [![Nextflow](https://img.shields.io/badge/nextflow-26.04.0-23aa62.svg)](https://www.nextflow.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A Nextflow workflow for spectral binning of flow infusion electrospray mass
spectrometry (FIE-MS) data with [binneR](https://github.com/aberHRML/binneR).
The workflow follows the dataset-directory input and execution profiles of
[nf-process-lcms](https://github.com/wilsontom/nf-process-lcms).

Each dataset runs in one task so that binneR can derive accurate m/z features
across its samples. Nextflow can process independent datasets concurrently.

## Requirements

Use Nextflow 26.04 or later and an R installation with binneR and its
dependencies. The workflow was tested with binneR 2.6.4. To install that version
into the R environment used by Nextflow, run the following in R.

```r
install.packages(c("BiocManager", "remotes"), repos = "https://cloud.r-project.org")
BiocManager::install("mzR")
remotes::install_github("aberHRML/binneR@v2.6.4", upgrade = "never")
```

Supply centroided MS1 spectra in mzML or mzXML format. The workflow also accepts
gzip-compressed files in either format. Convert and centroid vendor files first.
Use a directory for each set of samples with comparable acquisition settings and
an infusion window that can be shared across the acquisition series. Both
single-polarity acquisitions and polarity-switching acquisitions are supported.

## Run the workflow

Run the pipeline directly from GitHub. Nextflow downloads the workflow and
runs it where you launch the command, using the dataset paths you supply.

```bash
nextflow run wilsontom/nf-binner -profile local \
  --input '/data/study-a,/data/study-b' \
  -output-dir /data/fie-results
```

Use `-r` followed by a Git tag or commit SHA to reproduce a specific version.
From a local checkout, replace `wilsontom/nf-binner` with `.`.

The workflow reads files directly inside each input directory. Directory
basenames must be distinct because they name the published result directories.
The default output directory is `nf-results`. The reference workflow's
`--output` option is also supported. Use a new output directory for analyses
whose settings or sample sets differ.

| Parameter | Default | Use |
| --- | --- | --- |
| `--input` | Required | One or more comma-separated dataset directories. |
| `--scans` | Automatic | Inclusive scan range such as `5:13`, with at least two scans. Indices are one-based within each polarity and scan filter. |
| `--infusion_threshold` | `0.5` | Fraction of the peak of the mean total ion current profile used by binneR to detect the infusion window. Use a value strictly between 0 and 1. |
| `--bin_dp` | `2` | Decimal places for spectral binning, from 0 to 5. The default gives 0.01 m/z bins. |
| `--sample_info` | Generated | Optional CSV for a single input directory. |
| `--class_column` | `none` | Column in the sample CSV to pass to binneR for class-aware accurate-mass processing. |
| `--cpus` | `1` | Cores per dataset. Values above 1 use forked R workers. |
| `--memory` | Unset | Memory requested per dataset task in GB. For example, `--memory 32` requests 32 GB. |

For a single dataset with sample metadata and a known infusion window, run:

```bash
nextflow run wilsontom/nf-binner --input /data/study-a \
  --sample_info /data/samples.csv --class_column class --scans 5:13
```

The CSV requires an exact `fileName` basename for each sample, including its
extension and any `.gz` suffix. Each filename must be unique. CSV row order sets
sample order, and the workflow processes only the files listed there. Without a
CSV, it processes every supported file in filename order. You can supply
binneR's `fileOrder`, `injOrder`, `batch`, `block`, `name`, and `class` fields
alongside your own columns. The workflow fills in absent standard fields with
filename order, row order, batch and block 1, the filename stem, and class
`Unknown`, respectively.

### Slurm and Apptainer

Build or supply an Apptainer image with the same R dependencies. Use a
Nextflow config override for site-specific queue, account, memory, and time
settings as needed. The profile also accepts `--apptainer_cache_dir` and
`--apptainer_run_options`.

```bash
nextflow run wilsontom/nf-binner -profile hpc \
  --apptainer_image /shared/containers/binner.sif \
  --input /shared/data/study-a --cpus 4 --memory 32 \
  -output-dir /shared/results/fie
```

If a task cannot load binneR, check the failed task's `.command.run` for the
`apptainer exec` line and confirm it uses the intended image. Test the package
with the same R startup mode and home mount setting used by the task.

```bash
env -i PATH="$PATH" apptainer exec --no-home --pid /shared/containers/binner.sif \
  Rscript -e 'print(R.home()); print(.libPaths()); loadNamespace("binneR")'
```

The workflow uses normal R startup so that the image can configure its library
paths through `Renviron.site` or `Rprofile.site`. If a custom library is still
outside the search path, pass its path inside the image with
`--apptainer_run_options '--env R_LIBS_USER=/path/to/R/library'`.

## Results

One directory per dataset contains the following files.

| Output | Contents |
| --- | --- |
| `binned_intensities.csv` | One row per sample in processing order, with both polarities in the same matrix. Feature names begin with `n` for negative or `p` for positive. An `NA` means the sample had no retained features for that polarity. |
| `binanalysis.rds` | Complete binneR result, including accurate masses, bin metrics, sample metadata, and scan indices. Load it with `readRDS()` in an R environment with binneR installed. Input paths refer to staged task files. |

## Smoke test

Run `bash testing/run_smoke_test.sh` with Nextflow and binneR installed. It
uses the dual-polarity mzML fixture bundled with binneR and checks the published
intensity matrix, scan selection, and sample metadata.
