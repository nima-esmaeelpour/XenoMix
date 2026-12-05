# XenoMix

[![DOI](https://img.shields.io/badge/DOI-10.1093%2Fbioinformatics%2Fbtag791-blue)](https://doi.org/10.1093/bioinformatics/btag791)
[![R-CMD-check](https://github.com/nima-esmaeelpour/XenoMix/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/nima-esmaeelpour/XenoMix/actions/workflows/R-CMD-check.yaml)

XenoMix estimates how much mouse DNA is in human patient-derived xenograft (PDX) samples, directly from the raw IDAT files of Illumina methylation arrays (450k, EPIC and EPICv2). It needs no extra lab work, so it also works on existing datasets whose samples are no longer available.

It uses 15 Infinium Type I probes whose sequence is identical in human and mouse but whose single-base extension gives the other colour (red vs. green) in mouse DNA; EPICv2 carries all 15, EPIC and 450k 11 each. The background-corrected "wrong-colour" signal of these probes estimates the mouse fraction. Cross-species detection with Type I probes was first described by [Zhou et al. (2022)](https://doi.org/10.1016/j.xgen.2022.100144) for human DNA on mouse arrays; XenoMix addresses the reverse case.

<p align="center">
  <img src="man/figures/README-ground-truth.png" width="420" alt="Predicted versus known mouse fraction in eight human-mouse DNA mixtures; the points follow the diagonal with r = 0.997">
</p>

*Predicted vs. known mouse fraction in eight human–mouse DNA mixtures on EPICv2 ([E-MTAB-16743](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-16743)). XenoMix was further validated on 248 public samples from GEO.*

## Installation

```R
install.packages(c("BiocManager", "remotes"))
BiocManager::install("sesame")
sesameData::sesameDataCache()   # caches sesame's annotation data
remotes::install_github("nima-esmaeelpour/XenoMix")
```

XenoMix needs internet access when it runs: recent sesame versions download the array annotation in every R session.

XenoMix is also available as a module of [RnBeads](https://rnbeads.org).

## Usage

```R
library(XenoMix)
xeno_report <- run_xeno("path/to/idat/files", n_cores = 4)
```

`run_xeno()` returns one row per sample. `mouse_fraction` is the estimate (0 to 1); the other columns are the signals it is based on.

To check an installation, run the self-test. It downloads one EPICv2 sample with 45% mouse DNA (~30 MB) and checks that the estimate is between 40% and 50%:

```R
source(system.file("scripts", "test_installation.R", package = "XenoMix"))
```

## Reproducing the paper's figures

The scripts in [`plots/`](plots/) download the data (~4 GB from GEO, ~250 MB of ground-truth mixtures), run XenoMix and write the figures to `out/`:

```R
BiocManager::install(c("GEOquery", "Biobase"))
install.packages(c("dplyr", "ggplot2", "future", "future.apply"))

source("plots/plot_GEO_data.R")      # GEO datasets
source("plots/plot_ground_truth.R")  # ground-truth mixtures (figure above)
```

The paper states 249 GEO samples; the correct count is 248.

## Source code

XenoMix is developed on [GitHub](https://github.com/nima-esmaeelpour/XenoMix), where issues are welcome. The paper cites the copy on the [DKFZ GitLab](https://git.dkfz.de/b370/scepigen/XenoMix); the latest version is always on GitHub.

## Citation

> Esmaeelpour N, Mücke O, Altun G, Cornick J, Capone M, Sotillo R, Llamazares-Prada M, Plass C, Scherer M. XenoMix: estimating mouse content from DNA methylation data of Patient-Derived Xenograft models. *Bioinformatics* 2026;42(11):btag791. https://doi.org/10.1093/bioinformatics/btag791

For BibTeX, run `citation("XenoMix")` in R or use "Cite this repository" on GitHub.
