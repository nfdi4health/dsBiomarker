#'
#' @title Runs the regressions of the multivariate zero-inflated logistic normal model in one study
#' @description Internal function of \code{microbiomeMZILNPooledDS} and \code{microbiomeMZILNDS}:
#' checks the data for disclosure risks, prepares it and runs the regressions for each reference taxon.
#' @details The steps follow the function \code{MZILN} of the IFAA package by Quran Wu and Zhigang Li
#' (\doi{10.18129/B9.bioc.IFAA}), from which the internal functions are adapted. Instead of estimates,
#' the regressions return their cross products, from which the estimates are calculated: for the pooled
#' analysis on the client-side, for the analysis per study by \code{int.mzilnEstimates}.
#' @param experiment_dat the SummarizedExperiment object
#' @param microbVar_ds a string character with the microbiome variables of interest, separated by commas, or "all"
#' @param refTaxa_ds a string character with the reference taxa (denominators), separated by commas
#' @param allCov_ds a string character with the covariates, separated by commas; NULL for all covariates
#' @param sampleIDname a string character for the sample ID variable
#' @param adjust_method the method for the p value adjustment
#' @param fdrRate the false discovery rate
#' @param paraJobs the number of parallel jobs; not used, the regressions run one after another
#' @param taxDropThresh the number of non-zero sequencing reads at or below which a taxon is dropped
#' @param standardize a logical; if TRUE the covariates are standardized
#' @param verbose a logical; if TRUE progress messages are printed on the server
#' @param estimates a logical; if TRUE the additional disclosure checks for estimates that leave the
#' server are made (\code{int.disclosureCheckEstimates})
#' @return a list with the element \code{analysisResults}: per reference taxon the cross products of the
#' regressions (\code{estiList}), the number of samples and the number of taxa
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @import SummarizedExperiment
#' @import dsBase
#' @noRd
#'

int.mzilnRun <- function(experiment_dat,
                         microbVar_ds,
                         refTaxa_ds,
                         allCov_ds,
                         sampleIDname,
                         adjust_method,
                         fdrRate,
                         paraJobs,
                         taxDropThresh,
                         standardize,
                         verbose,
                         estimates = FALSE){

  sequentialRun = TRUE


  if(!(is.null(microbVar_ds))){
    microbVar <- unlist(strsplit(microbVar_ds, split=","))
  } else {
    microbVar <- microbVar_ds
  }

  if(!(is.null(refTaxa_ds))){
    refTaxa <- unlist(strsplit(refTaxa_ds, split=","))
  } else {
    refTaxa <- refTaxa_ds
  }

  if(!(is.null(allCov_ds))){
    allCov <- unlist(strsplit(allCov_ds, split=","))
  } else {
    allCov <- allCov_ds
  }



  int.disclosureCheck(experiment_dat)



  allFunc <- int.allUserFunc()

  results <- list()

  start.time <- proc.time()[3]

  assay_name <- names(SummarizedExperiment::assays(experiment_dat))
  MicrobData <- data.frame(t(SummarizedExperiment::assays(experiment_dat)[[assay_name]]))

  MicrobData$ID_char_1234 <- rownames(MicrobData)
  CovData <- data.frame(SummarizedExperiment::colData(experiment_dat))
  CovData$ID_char_1234 <- rownames(CovData)
  linkIDname <- "ID_char_1234"

  if (verbose) {
    runMeta <- int.metaData(
      MicrobData = MicrobData,
      CovData = CovData,
      linkIDname = linkIDname,
      sampleIDname = sampleIDname,
      testCov = allCov,
      taxDropThresh = taxDropThresh,
      standardize = standardize
    )
  } else {
    runMeta <- suppressMessages(
      int.metaData(
        MicrobData = MicrobData,
        CovData = CovData,
        linkIDname = linkIDname,
        sampleIDname = sampleIDname,
        testCov = allCov,
        taxDropThresh = taxDropThresh,
        standardize = standardize
      )
    )
  }


  data <- runMeta$data
  covariatesData <- runMeta$covariatesData
  binaryInd <- runMeta$binaryInd
  covsPrefix <- runMeta$covsPrefix
  Mprefix <- runMeta$Mprefix
  testCovInd <- runMeta$testCovInd
  testCovInOrder <- runMeta$testCovInOrder
  testCovInNewNam <- runMeta$testCovInNewNam
  ctrlCov <- runMeta$ctrlCov
  microbName <- runMeta$microbName
  newMicrobNames <- runMeta$newMicrobNames

  if (estimates) {
    # estimates leave the server: the model must not be close to saturated
    int.disclosureCheckEstimates(
      data = data,
      Mprefix = Mprefix,
      covsPrefix = covsPrefix,
      binaryInd = binaryInd,
      microbName = microbName,
      newMicrobNames = newMicrobNames,
      xNames = runMeta$xNames
    )
  }

  rm(runMeta)

  binaryInd_test <- testCovInd[testCovInd %in% binaryInd]

  nRef <- length(refTaxa)
  refTaxa_newNam <- newMicrobNames[microbName %in% refTaxa]


  if (length(refTaxa) > 0) {
    if (sum(refTaxa %in% microbName) != length(refTaxa)) {
      stop(
        "One or more of the specified reference taxa have no sequencing reads
      or are not in the data set. Double check the names of the reference taxa and their
           sparsity levels."
      )
    }
  }

  if (any(microbVar!="all")) {
    if (any(!(microbVar %in% microbName))) {
      stop("One or more taxon in microbVar is not available. Please double check")
    }
  }




  if (verbose) {
    results$analysisResults <- int.Regulariz_MZILN(
      data = data,
      nRef = nRef,
      sub_taxa = microbVar,
      testCovInd = testCovInd,
      testCovInOrder = testCovInOrder,
      testCovInNewNam = testCovInNewNam,
      microbName = microbName,
      binaryInd = binaryInd,
      binaryInd_test = binaryInd_test,
      covsPrefix = covsPrefix,
      Mprefix = Mprefix,
      refTaxa = refTaxa_newNam,
      adjust_method = adjust_method,
      paraJobs = paraJobs,
      fdrRate = fdrRate,
      sequentialRun = sequentialRun,
      allFunc = allFunc
    )
  } else {
    results$analysisResults <- suppressMessages(
      int.Regulariz_MZILN(
        data = data,
        nRef = nRef,
        sub_taxa = microbVar,
        testCovInd = testCovInd,
        testCovInOrder = testCovInOrder,
        testCovInNewNam = testCovInNewNam,
        microbName = microbName,
        binaryInd = binaryInd,
        binaryInd_test = binaryInd_test,
        covsPrefix = covsPrefix,
        Mprefix = Mprefix,
        refTaxa = refTaxa_newNam,
        adjust_method = adjust_method,
        paraJobs = paraJobs,
        fdrRate = fdrRate,
        sequentialRun = sequentialRun,
        allFunc = allFunc
      )
    )
  }





  return(results)

}
