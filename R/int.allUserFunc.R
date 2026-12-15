#'
#' @title Names the internal functions a parallel run needs
#' @description Internal function of the analysis functions: the names of the functions that are exported to the worker processes of a parallel run.
#' @details Adapted from the function \code{allUserFunc} of the IFAA package by Quran Wu and Zhigang Li
#' (\doi{10.18129/B9.bioc.IFAA}).
#' @return a character vector of function names
#'

int.allUserFunc <- function() {
  return(
    c(
      "int.dataRecovTrans",
      "int.AIcalcu",
      "int.lm_sparse"
    )
  )
}


