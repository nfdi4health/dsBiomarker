# dsBiomarker

Server-side package for biomarker analysis in DataSHIELD, starting with microbiome data.

<!-- badges: start -->
[![R-CMD-check](https://github.com/nfdi4health/dsIntestinalMicrobiomics/actions/workflows/r-cmd-check.yml/badge.svg)](https://github.com/nfdi4health/dsIntestinalMicrobiomics/actions/workflows/r-cmd-check.yml)
[![codecov](https://codecov.io/gh/nfdi4health/dsIntestinalMicrobiomics/graph/badge.svg)](https://codecov.io/gh/nfdi4health/dsIntestinalMicrobiomics)
<!-- badges: end -->

> **Renamed with release 2.0.0:** the package was called `dsIntestinalMicrobiomics` until then (its client `dsIntestinalMicrobiomicsClient`, now `dsBiomarkerClient`). The function names are unchanged. Release 2.0.0 is a breaking release: the 1.x versions are no longer maintained. The repository keeps its former name until it is renamed, so the links and the install line below still use it.

## About DataSHIELD

DataSHIELD is a software package for non-disclosive federated data analysis using a client - server function architecture. For further information, visit https://www.datashield.org.
This is the server-side part of the package. The corresponding client-side package is [dsBiomarkerClient](https://github.com/nfdi4health/dsIntestinalMicrobiomicsClient).

## What the package offers

The functions of this package run on the DataSHIELD servers of the studies. Analysts call them through the functions of dsBiomarkerClient, never directly.

| Server-side function | Type | Called by (client) | What it does |
|---|---|---|---|
| `summarizedExperimentDS` | assign | `ds.summarizedExperiment` | builds a SummarizedExperiment object from a data frame of microbiome variables (taxa) and one of covariates |
| `microbiomeMZILNDS` | aggregate | `ds.microbiomeMZILN(type = "split")` | multivariate zero-inflated logistic normal model in one study: associations of covariates with the ratios of taxa to a reference taxon, returned as estimates |
| `microbiomeMZILNPooledDS` | aggregate | `ds.microbiomeMZILN(type = "pooled")` | the same model across studies: returns the cross products of the regression, which the client sums over the studies |
| `microbiomeIFAAPooledDS` | aggregate | `ds.microbiomeIFAA` | the IFAA model with given reference taxa (covariates of interest and covariates to adjust for), across studies |

The data sets and other objects are given to the functions by name; a name is only ever looked up, never run as code.

### Disclosure checks

- Every microbiome variable needs at least `nfilter.tab` values that are not zero, and every covariate at least `nfilter.tab` values that are not missing.
- The model must not be too large for the data: the number of parameters per taxon (covariates and intercept) may not exceed the share `nfilter.glm` of the number of samples, nor of the number of samples in which a taxon is not zero; and both values of a binary covariate need at least `nfilter.tab` samples.

All analysis functions make both checks: the estimates of a model that is too large reproduce the data, and the cross products the pooled functions return give exactly these estimates.

`nfilter.tab` and `nfilter.glm` are the disclosure settings of the DataSHIELD server.

## Installation

The package is installed on the DataSHIELD server (Opal or Armadillo) by its administrator. It needs the Bioconductor package SummarizedExperiment. In R:

```r
install.packages("BiocManager")
BiocManager::install("SummarizedExperiment")

install.packages("remotes")
remotes::install_github("nfdi4health/dsIntestinalMicrobiomics")
```

## Acknowledgements

The models and most internal functions of this package (the files `R/int.*.R`) are adapted from the R package [IFAA](https://bioconductor.org/packages/IFAA) by Quran Wu and Zhigang Li (doi: [10.18129/B9.bioc.IFAA](https://doi.org/10.18129/B9.bioc.IFAA)). On the data of one study, `microbiomeMZILNDS` returns the estimates of `IFAA::MZILN`; the package's tests check this.

I am thankful for the help and support of the DataSHIELD Developer Team.

## Help and feedback

Questions, problems and ideas are welcome as [issues](https://github.com/nfdi4health/dsIntestinalMicrobiomics/issues).

## Contact

Florian.Schwarz@dife.de
