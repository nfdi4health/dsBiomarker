#'
#' @title Computes the multivariate zero-inflated logistic normal model
#' @description This function initiates a custom call of the native R function MZILN from the IFAA package
#' by Quran Wu and Zhigang Li (\doi{10.18129/B9.bioc.IFAA}).
#' @details The function computes a model from a SummarizedExperiment object with a given set of
#' microbiome taxa and covariates. In contrast to the native R function, only non-disclosive intermediary results will be send back to the analyst.
#'
#' The function stops when
#' \itemize{
#'   \item a microbiome variable has fewer non-zero values, or a covariate fewer non-missing values,
#'   than the disclosure setting \code{nfilter.tab},
#'   \item the number of parameters per taxon (the covariates and the intercept) exceeds the share
#'   \code{nfilter.glm} of the number of samples, or of the number of samples in which a taxon is not zero,
#'   \item a value of a binary covariate has fewer than \code{nfilter.tab} samples.
#' }
#' The cross products of a model that is too large for the data would give estimates that reproduce the data.
#' @param SumExp is a string character of the SummarizedExperiment object
#' @param microbVar_ds This takes a single or vector of microbiome variable names (e.g., taxa, OTU and ASV names) of interest. Default is "all" meaning all microbiome variables will be analyzed. If a subset of microbiome variables is specified, the output will only contain the specified variables, and p-value adjustment for multiple testing will only be applied to the subset.
#' @param refTaxa_ds is a string character for the microbiome variable denominator (can also be a vector of microbiome variables)
#' @param allCov_ds is a string character of covariates to be examined along the microbiome variables (can also be a vector of covariates).
#' @param sampleIDname is a string character for the sample ID variable.
#' @param adjust_method The adjusting method for p value adjustment. Default is "BY" for dependent FDR adjustment. It can take any adjustment method for the p.adjust function in R.
#' @param fdrRate The false discovery rate for identifying taxa/OTU/ASV associated with 'covariates'.
#' @param paraJobs If 'sequentialRun' is FALSE, this specifies the number of parallel jobs that will be registered to run the algoithm. If specified as NULL, it will automatically detect the cores to decide the number of parallel jobs.
#' @param taxDropThresh The threshold of number of non-zero sequencing reads for each taxon to be dropped from the analysis. Default is 0 which means that taxon without any sequencing reads will be dropped from the analysis.
#' @param standardize is a logical. If TRUE, the design matrix for X will be standardized in the analyses and the results. Default is FALSE.
#' @param verbose Whether the process message is printed out to the console. Default is TRUE.
#' @return {microbiomeMZILNPooledDS} returns a list consisting of intermediary results, mostly matrix crossproducts, from which estimates will be calculated on the client-side, and some additional information.
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @import SummarizedExperiment
#' @import dsBase
#' @export
#'


microbiomeMZILNPooledDS <- function(SumExp,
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
                          verbose = verbose)

  #### the return object needs to be specified better

  return(results)

}

# aggregate function
