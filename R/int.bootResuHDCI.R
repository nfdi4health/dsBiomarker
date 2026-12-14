#'
#' @title Runs the regressions for one reference taxon
#' @description Internal function of \code{int.Regulariz_MZILN} and \code{int.Regulariz_IFAA}: for every partition of the taxa, transforms the data and runs the regression.
#' @details Adapted from the function \code{bootResuHDCI} of the IFAA package by Quran Wu and Zhigang Li
#' (\doi{10.18129/B9.bioc.IFAA}). Unlike the original, the regressions return their cross products instead of estimates, so that they can be combined across studies, and no worker processes are started for a sequential run.
#' @param data the analysis data as prepared by \code{int.metaData}: one row per sample, the taxa and the covariates under their internal names
#' @param refTaxa the internal name of the reference taxon
#' @param originRefTaxNam the name of the reference taxon
#' @param maxDimension the largest number of cells of a design matrix that is used in one regression; larger data is subsampled
#' @param bootLassoAlpha not used; kept from the IFAA package
#' @param binPredInd the positions of the binary covariates among the covariates
#' @param covsPrefix the prefix of the internal names of the covariates
#' @param Mprefix the prefix of the internal names of the taxa
#' @param allFunc the names of the internal functions the worker processes of a parallel run need
#' @param unbalanceTaxa_ori_name the names of the taxa in the pairs of taxon and binary covariate whose association cannot be identified
#' @param unbalancePred_ori_name the names of the covariates in these pairs
#' @param testCovInOrder the names of the covariates of interest, in the order of the data
#' @param adjust_method the method for the p value adjustment
#' @param sequentialRun a logical; if TRUE the regressions run one after another and no worker processes are started
#' @param microbName the names of the taxa
#' @param fwerRate the false discovery rate; passed on with the results
#' @param paraJobs the number of parallel jobs, used only if \code{sequentialRun} is FALSE; NULL for the number of cores minus two
#' @param taxa_sepname_list_arg the partitions of the taxa: a list of vectors of internal names
#' @param subsamp_cut the number of subsamples is divided by this to get the number of runs
#' @return a list with one element per partition of the taxa: per run, the result of \code{int.lm_sparse} followed by what describes the regression (reference taxon, covariates of interest, number of runs, the partitions, number of covariates, the partition's number, the names of the taxa, the pairs that cannot be identified, the false discovery rate)
#' @import doRNG
#' @importFrom foreach foreach
#' @importFrom foreach registerDoSEQ
#' @importFrom parallelly availableCores
#' @importFrom parallel clusterExport
#' @importFrom doParallel registerDoParallel
#'

int.bootResuHDCI <- function(data,
                             refTaxa,
                             originRefTaxNam,
                             maxDimension = 434 * 5 * 10^5,
                             bootLassoAlpha = 0.05,
                             binPredInd,
                             covsPrefix,
                             Mprefix,
                             allFunc,
                             unbalanceTaxa_ori_name,
                             unbalancePred_ori_name,
                             testCovInOrder,
                             adjust_method,
                             sequentialRun,
                             microbName,
                             fwerRate,
                             paraJobs,
                             taxa_sepname_list_arg,
                             subsamp_cut = 3){
  results <- list()
  basicInfo <- int.dataInfo(
    data = data,
    binPredInd = binPredInd,
    covsPrefix = covsPrefix,
    Mprefix = Mprefix)

  taxaNames <- basicInfo$taxaNames
  ii <- which(basicInfo$taxaNames %in% refTaxa)
  predNames <- basicInfo$predNames
  nTaxa <- basicInfo$nTaxa
  nPredics <- basicInfo$nPredics

  nNorm <- nTaxa - 1
  nAlphaNoInt <- nPredics * nNorm
  nAlphaSelec <- nPredics * nTaxa

  countOfSelec <- rep(0, nAlphaSelec)
  resultsByRefTaxon <- list()

  taxa_sepname_list_noref <- lapply(taxa_sepname_list_arg, function(x) x[x!=refTaxa])
  taxa_sepname_list<-lapply(taxa_sepname_list_noref, function(x) c(x,refTaxa))

  taxa_sepname_list_noref_vec <- unlist(taxa_sepname_list_noref)
  taxa_sepname_numeric <- as.numeric(sub(pattern = Mprefix,
                                         replacement = "",
                                         x = taxa_sepname_list_noref_vec))


  if (length(paraJobs) == 0) {
    availCores <- parallelly::availableCores()
    if (is.numeric(availCores)) {
      paraJobs <- max(1, parallelly::availableCores() - 2)
    }
    if (!is.numeric(availCores)) {
      paraJobs <- 1
    }
  }

  if (!sequentialRun){
    message(
      paraJobs,
      " parallel jobs are registered for analyzing reference taxa in Phase 2")
  }

  if (sequentialRun) {
    foreach::registerDoSEQ()
  } else {
    # worker processes only for a parallel run, and always stopped again
    cl <- parallel::makeCluster(paraJobs)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    parallel::clusterExport(
      cl = cl,
      varlist = allFunc,
      envir = environment()
    )

    doParallel::registerDoParallel(cl)
  }

  i <- numeric(0)

  phase2res <- foreach::foreach(
    i = seq_len(length(taxa_sepname_list)),
    .multicombine = TRUE,
    .errorhandling = "pass"
  ) %dorng% {
    data_sub_taxa <- data[, c(taxa_sepname_list[[i]], predNames)]
    dataForEst <- int.dataRecovTrans(
      data = data_sub_taxa,
      ref = refTaxa,
      Mprefix = Mprefix,
      covsPrefix = covsPrefix,
      binPredInd = binPredInd
    )
    x <- dataForEst$xTildalong
    y <- dataForEst$UtildaLong

    xCol <- ncol(x)

    maxSubSamplSiz <- min(100000, floor(maxDimension / xCol))
    nToSamplFrom <- length(y)
    subSamplK <- ceiling(nToSamplFrom / maxSubSamplSiz)
    if (subSamplK == 1) {
      maxSubSamplSiz <- nToSamplFrom
    }

    nRuns <- (ceiling(subSamplK / subsamp_cut))

    bootResu_k <- list()
      for (k in seq_len(nRuns)) {
        rowToKeep <- sample(nToSamplFrom, maxSubSamplSiz)
        xSub <- x[rowToKeep, ]
        ySub <- y[rowToKeep]
        bootResu <- int.lm_sparse(x = xSub, y = ySub)
        bootResu_k[[k]] <- bootResu
        bootResu_k[[k]][[9]] <- originRefTaxNam
        bootResu_k[[k]][[10]] <- testCovInOrder
        bootResu_k[[k]][[11]] <- nRuns
        bootResu_k[[k]][[12]] <- taxa_sepname_list
        bootResu_k[[k]][[13]] <- nPredics
        bootResu_k[[k]][[14]] <- i
        bootResu_k[[k]][[15]] <- microbName
        bootResu_k[[k]][[16]] <- unbalanceTaxa_ori_name
        bootResu_k[[k]][[17]] <- unbalancePred_ori_name
        bootResu_k[[k]][[18]] <- fwerRate
      }

    return(bootResu_k)

  }

  return(phase2res)

}
