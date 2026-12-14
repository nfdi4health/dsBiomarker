#'
#' @title Computes the multivariate zero-inflated logistic normal model in one study
#' @description This function computes what the native R function MZILN from the IFAA package computes,
#' for the data of one study, and returns the estimates.
#' @details The function computes a model from a SummarizedExperiment object with a given set of
#' microbiome taxa and covariates: the associations of the covariates with the ratios of the taxa to
#' the reference taxa. It is the server-side function of \code{ds.microbiomeMZILN} with
#' \code{type = "split"}; \code{microbiomeMZILNPooledDS} is the one for \code{type = "pooled"}.
#'
#' The method and the internal functions are those of the IFAA package by Quran Wu and Zhigang Li
#' (\doi{10.18129/B9.bioc.IFAA}); on the same data the function returns the estimates of
#' \code{IFAA::MZILN}.
#'
#' Because estimates leave the server, the function stops when
#' \itemize{
#'   \item a microbiome variable has fewer non-zero values, or a covariate fewer non-missing values,
#'   than the disclosure setting \code{nfilter.tab} (as in \code{microbiomeMZILNPooledDS}),
#'   \item the number of parameters per taxon (the covariates and the intercept) exceeds the share
#'   \code{nfilter.glm} of the number of samples, or of the number of samples in which a taxon is not zero,
#'   \item a value of a binary covariate has fewer than \code{nfilter.tab} samples.
#' }
#' @param SumExp is a string character of the SummarizedExperiment object
#' @param microbVar_ds This takes a single or vector of microbiome variable names (e.g., taxa, OTU and ASV names) of interest, separated by commas. "all" means all microbiome variables will be analyzed. If a subset of microbiome variables is specified, the output will only contain the specified variables, and p-value adjustment for multiple testing will only be applied to the subset.
#' @param refTaxa_ds is a string character for the microbiome variable denominator (several microbiome variables separated by commas)
#' @param allCov_ds is a string character of covariates to be examined along the microbiome variables (several covariates separated by commas). NULL means all covariates.
#' @param sampleIDname is a string character for the sample ID variable.
#' @param adjust_method The adjusting method for p value adjustment. It can take any adjustment method for the p.adjust function in R.
#' @param fdrRate The false discovery rate for identifying taxa/OTU/ASV associated with 'covariates'.
#' @param paraJobs is not used: the regressions run one after another on the server.
#' @param taxDropThresh The threshold of number of non-zero sequencing reads for each taxon to be dropped from the analysis. 0 means that taxon without any sequencing reads will be dropped from the analysis.
#' @param standardize is a logical. If TRUE, the design matrix for X will be standardized in the analyses and the results.
#' @param verbose Whether the process message is printed out on the server.
#' @return \code{microbiomeMZILNDS} returns a data frame with one row per reference taxon, taxon and covariate:
#' the estimate, its standard error, the confidence interval, the unadjusted and the adjusted p value,
#' the false discovery rate, whether the adjusted p value is below it, and the adjustment method.
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @importFrom stats p.adjust
#' @importFrom stringr str_order
#' @export
#'


microbiomeMZILNDS <- function(SumExp,
                              microbVar_ds,
                              refTaxa_ds,
                              allCov_ds,
                              sampleIDname,
                              adjust_method,
                              fdrRate,
                              paraJobs,
                              taxDropThresh,
                              standardize,
                              verbose){

  experiment_dat <- int.loadServersideObject(SumExp, permitted.classes = "SummarizedExperiment", env = parent.frame())

  results <- int.mzilnRun(experiment_dat = experiment_dat,
                          microbVar_ds = microbVar_ds,
                          refTaxa_ds = refTaxa_ds,
                          allCov_ds = allCov_ds,
                          sampleIDname = sampleIDname,
                          adjust_method = adjust_method,
                          fdrRate = fdrRate,
                          paraJobs = paraJobs,
                          taxDropThresh = taxDropThresh,
                          standardize = standardize,
                          verbose = verbose,
                          estimates = TRUE)

  if(!(is.null(microbVar_ds))){
    sub_taxa <- unlist(strsplit(microbVar_ds, split=","))
  } else {
    sub_taxa <- "all"
  }

  estiList <- results$analysisResults$estiList

  per_refTaxon <- list()

  for (ref_tax in names(estiList)){

    estimates <- int.mzilnEstimates(phase2res = estiList[[ref_tax]], Mprefix = "microb")

    per_covariate <- list()

    for (j in rownames(estimates$est_save_mat)){

      est_res <- data.frame(Taxa = colnames(estimates$est_save_mat),
                            RefTaxa = ref_tax,
                            Covariate = j,
                            Estimate = estimates$est_save_mat[j, ],
                            Std.Error = estimates$se_mat[j, ],
                            CI_lower = estimates$CI_low_mat[j, ],
                            CI_upper = estimates$CI_up_mat[j, ],
                            p.value_unadj = estimates$p_value_save_mat[j, ],
                            stringsAsFactors = FALSE)

      if (any(sub_taxa != "all")) {
        est_res <- est_res[est_res$Taxa %in% sub_taxa, , drop = FALSE]
      }

      # the adjustment is made per reference taxon and covariate, over the taxa of interest
      est_res$p.value_adj <- stats::p.adjust(est_res$p.value_unadj, adjust_method)

      per_covariate[[j]] <- est_res

    }

    unordered <- do.call("rbind", per_covariate)
    per_refTaxon[[ref_tax]] <- unordered[stringr::str_order(unordered$Taxa, decreasing = FALSE, numeric = TRUE), ]

  }

  outcome <- do.call("rbind", per_refTaxon)
  rownames(outcome) <- NULL

  outcome$FDR <- fdrRate
  outcome$Significance <- outcome$p.value_adj < fdrRate
  outcome$Significance[is.na(outcome$Significance)] <- FALSE
  outcome$Adjustment_Method <- adjust_method

  return(outcome)

}

# aggregate function
