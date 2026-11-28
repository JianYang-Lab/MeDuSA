#' @useDynLib MeDuSA, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom methods new is slot slotNames
#' @importFrom mgcv s gam anova.gam
#' @importFrom stats offset
NULL

#' Legacy Dense Spectral REML Wrapper
#'
#' Fits the 1D variance-component linear mixed model
#' \eqn{y = X \beta + u + \epsilon} via error-contrast spectral profiled REML.
#' Retained for backwards compatibility with MeDuSA v1.0.
#'
#' @name reml
#' @usage reml(start, X, y, Z, maxiter, S)
#' @param start Legacy numeric starting values retained for API compatibility.
#' @param X Numeric fixed-effect design matrix (\eqn{n \times p}).
#' @param y Numeric response vector of length \eqn{n}.
#' @param Z List containing the random-effect design matrix \eqn{Z_1} (\eqn{n \times c}).
#' @param maxiter Legacy integer iteration limit retained for API compatibility.
#' @param S Symmetric \eqn{c \times c} random-effect correlation matrix (use \code{diag(ncol(Z[[1]]))} for identity).
#' @return An unnamed list of three matrices \code{list(Vi, varcmp, LogL)} matching the legacy C++ interface.
#' @export reml
NULL
