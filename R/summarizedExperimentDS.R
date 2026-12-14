#'
#' @title Computes the SummarizedExperiment object
#' @description This function calls the native R function from Bioconductor
#' @details The function computes a SummarizedExperiment object from a data.frame with a given set of
#' microbiome and covariate data.
#' @param microbiomeData is a string character of microbiome variables of interest (can be a vector of names)
#' @param covariateData is a string character of covariate variables of interest (can be a vector of names)
#' @return the object specified by the \code{newobj} argument of \code{ds.summarizedExperiment} or default name \code{sumExp.newobj}
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @import SummarizedExperiment
#' @export
#'


summarizedExperimentDS <- function(microbiomeData, covariateData){

  microbiomeData <- int.loadServersideObject(microbiomeData, permitted.classes = c("data.frame", "matrix"), env = parent.frame())
  covariateData <- int.loadServersideObject(covariateData, permitted.classes = c("data.frame", "matrix"), env = parent.frame())


  # Computes the summarizedExperiment object

  outcome <- SummarizedExperiment::SummarizedExperiment(assays = list(MicrobiomeData = t(microbiomeData)), colData =covariateData)


  # the SummarizedExperiment object is assigned to the data servers
  return(outcome)



}


