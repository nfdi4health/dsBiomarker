# Makes tests/testthat/fixtures/ifaa_mziln.rds: the results of IFAA::MZILN
# (Bioconductor) on the made-up data of the tests, which the tests compare
# microbiomeMZILNDS with. Stored, so that the tests don't need IFAA
# installed (its release for the previous R version could not be installed
# in December 2026, because a package it imports had left CRAN).
#
# Run from the package's root when the data of the tests changes
# (make_microbiome_data() in tests/testthat/helper-data.R), or to compare
# with a newer IFAA:
#   Rscript data-raw/ifaa_mziln_reference.R

source("tests/testthat/helper-data.R")

ifaa_mziln <- function(data, taxa, refTaxa, covariates){
  experiment <- SummarizedExperiment::SummarizedExperiment(
    assays = list(MicrobData = t(data[, taxa])),
    colData = data[, covariates])
  result <- suppressMessages(IFAA::MZILN(experiment_dat = experiment,
                                         microbVar = "all",
                                         refTaxa = refTaxa,
                                         allCov = covariates,
                                         sequentialRun = TRUE,
                                         verbose = FALSE))
  as.data.frame(result$full_results)
}

reference <- list(
  # test "microbiomeMZILNDS returns the estimates of IFAA::MZILN"
  six_taxa = ifaa_mziln(make_microbiome_data(2),
                        taxa = paste0("taxon", 1:6),
                        refTaxa = c("taxon1", "taxon3"),
                        covariates = c("age", "sex", "bmi")),
  # test "microbiomeMZILNDS puts the partitions of many taxa together as IFAA::MZILN does"
  many_taxa = ifaa_mziln(make_microbiome_data(3, n = 150, n_taxa = 140, zero_share = 0.3),
                         taxa = paste0("taxon", 1:140),
                         refTaxa = "taxon1",
                         covariates = c("age", "sex")),
  ifaa_version = as.character(utils::packageVersion("IFAA")),
  r_version = as.character(getRversion())
)

saveRDS(reference, "tests/testthat/fixtures/ifaa_mziln.rds", version = 2)
