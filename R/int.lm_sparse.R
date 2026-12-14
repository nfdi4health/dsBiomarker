#'
#' @title Computes the cross products of a linear regression with a sparse design matrix
#' @description Internal function of \code{int.bootResuHDCI}: prepares a linear regression without disclosing the data.
#' @details Adapted from the function \code{lm_sparse} of the IFAA package by Quran Wu and Zhigang Li
#' (\doi{10.18129/B9.bioc.IFAA}). Unlike the original, it returns the cross products instead of the estimates: these can be summed across studies for a pooled analysis.
#' @param x the design matrix
#' @param y the outcome vector
#' @param intercept a logical; if TRUE an intercept is added
#' @param tol the tolerance for finding linearly dependent columns
#' @return a list of eight elements: the cross products X'X, X'y and y'y, the number of columns of the design matrix, the residual degrees of freedom, the columns that are kept (linearly independent), the column names and whether an intercept was added
#' @importFrom MatrixExtra as.csc.matrix
#' @importFrom MatrixExtra cbind2
#' @importFrom Matrix qrR
#' @importFrom Matrix qr
#' @importFrom Matrix crossprod
#'

int.lm_sparse <- function(x, y,intercept=FALSE, tol = 1e-07){

  nobs   <- length(y)
  nvar   <- ncol(x) + intercept

  if(!methods::is(x,"dgCMatrix")) x <- MatrixExtra::as.csc.matrix(x)
  if (intercept) {
    x <- MatrixExtra::cbind2(1,x)
    qrX <- base::qr(x, tol = tol)
    dfr  <- nobs - qrX$rank
    keep <- qrX$pivot[seq_len(qrX$rank)]
    newX   <- x[ , keep]
  }else{
    qrX1 <- Matrix::qr(x)
    qrX <- base::qr(as.matrix(Matrix::qrR(qrX1)), tol = tol )
    dfr  <- nobs - qrX$rank
    keep <- qrX$pivot[seq_len(qrX$rank)]
    newX   <- x[ , keep]
  }

  xnames <- colnames(x)

  XTX    <- Matrix::crossprod(newX)
  Xy     <- Matrix::crossprod(newX, y)
  yy     <- Matrix::crossprod(y)

  outcome <- list(XTX, Xy, yy, nvar, dfr, keep, xnames, intercept)


  return(outcome)
}
