#'
#' @title Calculates the estimates of the multivariate zero-inflated logistic normal model for one reference taxon
#' @description Internal function of \code{microbiomeMZILNDS}: turns the cross products of the
#' regressions into estimates, standard errors, confidence intervals and p values.
#' @details Follows the functions \code{lm_sparse} and \code{bootResuHDCI} of the IFAA package by
#' Quran Wu and Zhigang Li (\doi{10.18129/B9.bioc.IFAA}), which calculate the same values inside the
#' regression. Associations that cannot be identified (a binary covariate that is nearly constant
#' among the samples in which a taxon is not zero) are set to NA, as in the IFAA package.
#' @param phase2res the result of \code{int.bootResuHDCI} for one reference taxon: per partition of
#' the taxa and per run the cross products of the regression and what describes them
#' @param Mprefix the prefix of the internal names of the taxa
#' @return a list of five matrices with one row per covariate and one column per taxon other than the
#' reference taxon: \code{est_save_mat}, \code{se_mat}, \code{CI_low_mat}, \code{CI_up_mat} and
#' \code{p_value_save_mat} (unadjusted p values)
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @importFrom Matrix crossprod
#' @importFrom stats pnorm
#' @noRd
#'

int.mzilnEstimates <- function(phase2res, Mprefix){

  failed <- vapply(phase2res, function(x){inherits(x, "error")}, logical(1))
  if(any(failed)){
    stop("The regression failed: ", conditionMessage(phase2res[[which(failed)[1]]]), call.=FALSE)
  }

  # what describes the regressions is the same in every partition and run
  info <- phase2res[[1]][[1]]
  originRefTaxNam <- info[[9]]
  testCovInOrder <- info[[10]]
  nRuns <- info[[11]]
  taxa_sepname_list <- info[[12]]
  nPredics <- info[[13]]
  microbName <- info[[15]]
  unbalanceTaxa_ori_name <- info[[16]]
  unbalancePred_ori_name <- info[[17]]

  nTestcov <- length(testCovInOrder)

  per_partition <- lapply(phase2res, function(runs){

    i <- runs[[1]][[14]]

    estimate_sum <- 0
    se_sum <- 0

    for (run in runs){

      XTX <- run[[1]]
      Xy <- run[[2]]
      yy <- run[[3]]
      nvar <- run[[4]]
      dfr <- run[[5]]
      keep <- as.vector(run[[6]])

      coef <- Matrix::solve(XTX, Xy, tol = 1e-7)
      coefficients <- rep(NA, nvar)
      coefficients[keep] <- as.vector(coef)

      RSS <- yy - 2 * Matrix::crossprod(coef, Xy) + Matrix::crossprod(coef, Matrix::crossprod(XTX, coef))
      var_res <- as.numeric(RSS) / dfr

      se_coef <- rep(NA, nvar)
      inv <- Matrix::solve(XTX, diag(nrow(XTX)), tol = 1e-7)
      se_coef[keep] <- sqrt(var_res * Matrix::diag(inv))

      estimate_sum <- estimate_sum + coefficients
      se_sum <- se_sum + se_coef

    }

    boot_est <- estimate_sum / nRuns
    se_est_all <- se_sum / nRuns

    nTaxaPartition <- length(taxa_sepname_list[[i]]) - 1

    est_save_mat <- matrix(nrow = nTestcov, ncol = nTaxaPartition)
    se_mat <- matrix(nrow = nTestcov, ncol = nTaxaPartition)

    for (ii in seq_len(nTestcov)) {
      est_save_mat[ii, ] <- boot_est[seq(ii + 1, length(boot_est), nPredics + 1)]
      se_mat[ii, ] <- se_est_all[seq(ii + 1, length(se_est_all), nPredics + 1)]
    }

    list(est_save_mat = est_save_mat, se_mat = se_mat)

  })

  # the partitions side by side, with the taxa back in their original order
  taxa_noref <- unlist(lapply(taxa_sepname_list, function(x){x[-length(x)]}))
  taxa_order <- order(as.numeric(sub(pattern = Mprefix, replacement = "", x = taxa_noref)), decreasing = FALSE)

  est_save_mat <- do.call(cbind, lapply(per_partition, function(x){x[["est_save_mat"]]}))[, taxa_order, drop = FALSE]
  se_mat <- do.call(cbind, lapply(per_partition, function(x){x[["se_mat"]]}))[, taxa_order, drop = FALSE]

  results <- list(est_save_mat = est_save_mat,
                  se_mat = se_mat,
                  CI_low_mat = est_save_mat - 1.96 * se_mat,
                  CI_up_mat = est_save_mat + 1.96 * se_mat,
                  p_value_save_mat = (1 - stats::pnorm(abs(est_save_mat / se_mat))) * 2)

  colname_use <- microbName[microbName != originRefTaxNam]

  results <- lapply(results, function(x){

    rownames(x) <- testCovInOrder
    colnames(x) <- colname_use

    if (length(unbalanceTaxa_ori_name) > 0) {
      x[cbind(unbalancePred_ori_name, unbalanceTaxa_ori_name)] <- NA
    }

    x

  })

  return(results)

}
