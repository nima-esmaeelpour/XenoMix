# XenoMix
XenoMix is an R package designed to detect and quantify host (murine) DNA contamination in human patient-derived xenograft (PDX) samples profiled with Illumina Infinium Methylation arrays (450k, EPIC and EPICv2).

## Overview 
A critical challenge in PDX research is the presence of murine-derived cells from the tumor microenvironment that are co-harvested with the human tumor fraction. XenoMix provides a robust *in silico* solution to estimate this contamination directly from raw methylation data without requiring additional laboratory work.

The algorithm identifies 15 inter-species informative probes from the Infinium Type I design that possess 100% sequence identity between human and mouse genomes but yield discordant single-base extension colors (Red vs. Green). By calculating the "wrong-color" signal fraction, the package provides a high-precision estimate of murine content.

## Background & Inspiration
The technical capacity for cross-species detection using Infinium Type I probes was first described by [Zhou et al. (2022)](https://doi.org/10.1016/j.xgen.2022.100144) for human DNA on mouse-specific arrays. XenoMix establishes the first formalized framework and background-correction logic to address the reciprocal case of murine contamination on human targeted arrays.

## Key Features
- Accurate Quantification: Achieved a validation `r = 0.997` on ground-truth human-mouse DNA mixtures.
- Retrospective Analysis: Quantify contamination in existing datasets where physical samples are no longer accessible.
- Validated on Real-World Data: Performance confirmed across 249 publicly available samples from the Gene Expression Omnibus (GEO).

# Installation

## Requirements

XenoMix requires the [sesame](https://www.bioconductor.org/packages/release/bioc/html/sesame.html) R package, which can be installed from Bioconductor:
```R
# install.packages("BiocManager")
BiocManager::install("sesame")
```

Sesame requires a one-time download of array manifests to your local machine:
```R
library(sesameData)
sesameDataCache()
```

## Install XenoMix

You can install the development version of XenoMix from GitHub with:
```R
# install.packages("devtools")
devtools::install_gitlab("b370/scepigen/XenoMix", host="git.dkfz.de")
```

# Quick Start
```R
library(XenoMix)

# Run the contamination estimate on a directory of IDAT files
xeno_report <- run_xeno("path/to/idat/files")

# Speed up reading by using multiple cores
xeno_report <- run_xeno("path/to/idat/files", n_cores = 4)

# View the results (predicted mouse fraction)
print(xeno_report)
```

# Verification with Test Dataset

To verify that XenoMix is installed correctly and the `sesame` manifests are working, you can run the provided test script. This script downloads one EPICv2 IDAT pair (approx. 30 MB) of a 45% mouse / 55% human DNA mixture from ArrayExpress ([E-MTAB-16743](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-16743)) and checks that XenoMix estimates a mouse fraction between 40% and 50%.

### Instructions
Run the following in your R console (requires an internet connection):
```R
source(system.file("scripts", "test_installation.R", package = "XenoMix"))
```

# Reproduce Publication Figures

To ensure transparency and reproducibility, we provide the complete pipeline used to generate the figures in our paper. This process involves downloading ~20GB of raw data from the Gene Expression Omnibus (GEO), processing it through `XenoMix`, and generating the final PDF plots.

### Additional Dependencies
The reproduction scripts require a few extra packages for data handling and visualization:

```R
BiocManager::install(c("sesameData", "GEOquery", "Biobase"))
install.packages(c("dplyr", "ggplot2", "stringr", "future", "future.apply", "R.utils", "purrr"))
```

### Run the Full Pipeline
```R
# Note: This will download several GBs of data and may take significant time depending on your connection and CPU.
source("plots/plot_GEO_data.R")
```

All intermediate data frames and final PDF figures will be saved automatically to a newly created out/ directory.

### Generate the Ground Truth Validation Figure

To generate the validation figure using the ground-truth human-mouse DNA mixture dataset (E-MTAB-16743), run:
```R
source("plots/plot_ground_truth.R")
```

This script downloads ~250 MB of raw IDAT data and generates a validation plot showing the correlation between known mixture percentages and XenoMix predictions (`r = 0.997`). The plot is saved to `out/ground_truth_validation.pdf`.
