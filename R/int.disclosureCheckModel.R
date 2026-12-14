#'
#' @title Checks whether the model is small enough for its results to leave the server
#' @description Internal function of the analysis functions (\code{microbiomeMZILNDS},
#' \code{microbiomeMZILNPooledDS}, \code{microbiomeIFAAPooledDS}): stops when the model is too close to
#' saturated for its results to be returned.
#' @details Estimates of a model with (nearly) as many parameters as observations reproduce the
#' observations, and the cross products the pooled functions return give exactly these estimates on
#' the client-side. As in the regression functions of dsBase, the number of parameters must not exceed
#' the share \code{nfilter.glm} of the number of observations. Each ratio of a taxon to the reference
#' taxon has one parameter per covariate and an intercept, so the rule is applied to the number of
#' samples and to the number of samples in which each taxon is not zero. In addition, both values of
#' a binary covariate need at least \code{nfilter.tab} samples.
#' @param data the analysis data as prepared by \code{int.metaData}: one row per sample, the taxa and
#' covariates under their internal names
#' @param Mprefix the prefix of the internal names of the taxa
#' @param covsPrefix the prefix of the internal names of the covariates
#' @param binaryInd the positions of the binary covariates among the covariates
#' @param microbName the names of the taxa
#' @param newMicrobNames the internal names of the taxa, in the order of \code{microbName}
#' @param xNames the names of the covariates
#' @return nothing; the function stops with the names of the variables that do not pass
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @noRd
#'

int.disclosureCheckModel <- function(data, Mprefix, covsPrefix, binaryInd, microbName, newMicrobNames, xNames){

  thr <- dsBase::listDisclosureSettingsDS()
  nfilter.tab <- as.numeric(thr$nfilter.tab)
  nfilter.glm <- as.numeric(thr$nfilter.glm)

  data.info <- int.dataInfo(data = data, Mprefix = Mprefix, covsPrefix = covsPrefix, binPredInd = binaryInd)

  # parameters per ratio of a taxon to the reference taxon: the covariates and the intercept
  nParameters <- data.info$nPredics + 1

  if(nParameters > nfilter.glm * data.info$nSub){
    stop("The model has too many parameters for the number of samples (", nParameters, " parameters per taxon, ",
         data.info$nSub, " samples), leading to a possible risk of disclosure. Please simplify the model.", call.=FALSE)
  }

  nonZero <- colSums(data[, data.info$taxaNames, drop = FALSE] > 0)
  sparse_taxa <- data.info$taxaNames[nParameters > nfilter.glm * nonZero]

  if(length(sparse_taxa) > 0){
    stop("The following microbiome variables have too few non-zero values for a model with ", nParameters,
         " parameters per taxon, leading to a possible risk of disclosure: ",
         paste0(microbName[match(sparse_taxa, newMicrobNames)], collapse = ", "),
         ". Please remove them or simplify the model.", call.=FALSE)
  }

  if(length(binaryInd) > 0){

    binaryNames <- data.info$predNames[binaryInd]
    smallest_group <- vapply(binaryNames, function(x){min(table(data[, x]))}, numeric(1))
    unbalanced <- binaryInd[smallest_group < nfilter.tab]

    if(length(unbalanced) > 0){
      stop("The following binary covariates have a value with fewer samples than the disclosure threshold allows: ",
           paste0(xNames[unbalanced], collapse = ", "), call.=FALSE)
    }

  }

  invisible(NULL)

}
