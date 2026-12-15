#'
#' @title Checks the variables of a SummarizedExperiment object for disclosure risks
#' @description Internal function of the analysis functions: stops when a microbiome variable or a
#' covariate has too few usable values.
#' @details Every microbiome variable needs at least \code{nfilter.tab} values that are not zero (a
#' missing value counts as zero), and every covariate at least \code{nfilter.tab} values that are not
#' missing. \code{nfilter.tab} is the disclosure setting of the server. All variables of the object are
#' checked, also those that are not part of the analysis.
#' @param experiment_dat the SummarizedExperiment object
#' @return nothing; the function stops with the names of the variables that do not pass
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @noRd
#'

int.disclosureCheck <- function(experiment_dat){

  thr <- dsBase::listDisclosureSettingsDS()
  nfilter.tab <- as.numeric(thr$nfilter.tab)

  microbiome <- as.data.frame(t(SummarizedExperiment::assays(experiment_dat)[["MicrobiomeData"]]))
  covariates <- as.data.frame(SummarizedExperiment::colData(experiment_dat))

  # number of values that cannot be used: zeros (or missing values) and missing values
  count_microbiome <- vapply(microbiome, function(x){sum(is.na(x) | x == 0)}, numeric(1))
  count_covariates <- vapply(covariates, function(x){sum(is.na(x))}, numeric(1))

  threshold_ds <- (dim(experiment_dat)[2] - nfilter.tab)

  count_combined <- c(count_microbiome, count_covariates)
  unsuitable_variables <- names(count_combined)[!(count_combined <= threshold_ds)]

  if(length(unsuitable_variables) > 0){

    stop(paste0("Not all variables of interest pass the disclosure check: ", paste0(unsuitable_variables, collapse = ", ")),  call.=FALSE)

  }

  invisible(NULL)

}
