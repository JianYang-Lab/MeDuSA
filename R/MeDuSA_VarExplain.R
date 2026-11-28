################################################################################
## MeDuSA_VarExplain v2.0: Standardized Unweighted Independent-Cell
## Reference Variance-Explained Diagnostic with Finite-Sample Spectral RLRT
################################################################################

#' Estimate Standardized Reference Variance Explained (PVE) & Finite-Sample RLRT
#'
#' Fits the standardized, unweighted, independent-cell working mixed model
#' (\eqn{A = Z_{\mathrm{std}} Z_{\mathrm{std}}^\top / c}) to estimate the
#' marginal average-diagonal variance fraction (PVE) explained by focal
#' single-cell profiles across signature genes, and tests \eqn{H_0: \sigma_g^2 = 0}
#' via finite-sample Crainiceanu-Ruppert spectral RLRT simulation (plus
#' asymptotic LRT mixture and approximate 2x2 Fisher-information Wald statistics).
#'
#' Note that this diagnostic follows MeDuSA v1.0's standardized independent-cell
#' working model and does not incorporate downstream gene weights, CAR, density
#' balancing, or GP priors. Finite-sample RLRT calibration holds conditional on
#' fixed marker genes under the Gaussian null contrast model; when markers are
#' selected using the same bulk expression matrix, p-values reflect
#' post-selection inference.
#'
#' @param MeDuSA_obj A \code{\linkS4class{MeDuSA_Object}} returned by
#'   \code{\link{MeDuSA}}.
#' @param maxiter Legacy parameter retained for API compatibility.
#' @param ncpu Legacy parameter retained for API compatibility.
#' @param test Primary p-value reported in \code{Pval_VarExplain}:
#'   \code{"rlrt"} (default; finite-sample Crainiceanu-Ruppert RLRT, requires
#'   \code{n_rlrt_sim > 0}),
#'   \code{"lrt"} (uses \code{"rlrt"} if \code{n_rlrt_sim > 0}, or asymptotic
#'   \eqn{0.5\chi_0^2 + 0.5\chi_1^2} if \code{n_rlrt_sim == 0}), or
#'   \code{"wald"} (approximate scale-invariant 2x2 Fisher-information Wald).
#' @param n_rlrt_sim Non-negative integer number of Monte Carlo null draws from
#'   the residual-contrast spectrum for finite-sample RLRT calibration (default
#'   2000; shared across all bulk samples in C++).
#' @param seed Random seed for finite-sample RLRT simulation (default 42).
#'
#' @return The input \code{MeDuSA_obj} with updated \code{@VarianceExplain}
#'   containing \code{VarExplain} (standardized reference PVE),
#'   \code{LRT_VarExplain}, \code{Pval_RLRT} (finite-sample RLRT, or \code{NA}
#'   when \code{n_rlrt_sim == 0}), \code{Pval_LRT} (equal to \code{Pval_RLRT}
#'   when \code{n_rlrt_sim > 0} and \code{Pval_LRT_asymp} otherwise),
#'   \code{Pval_LRT_asymp}, \code{Wald_VarExplain}, \code{Pval_Wald_approx},
#'   \code{Wald_Identifiable}, \code{Chi_VarExplain}, and \code{Pval_VarExplain}.
#' @export
MeDuSA_VarExplain <- function(MeDuSA_obj, maxiter = 1000, ncpu = 1,
                              test = c("rlrt", "lrt", "wald"),
                              n_rlrt_sim = 2000L, seed = 42L) {
  test <- match.arg(test)
  if (!methods::is(MeDuSA_obj, "MeDuSA_Object")) {
    stop("Please input a valid MeDuSA_Object.")
  }
  if (length(n_rlrt_sim) != 1L || !is.numeric(n_rlrt_sim) || !is.finite(n_rlrt_sim) ||
      n_rlrt_sim < 0 || n_rlrt_sim != floor(n_rlrt_sim) || n_rlrt_sim > .Machine$integer.max) {
    stop("'n_rlrt_sim' must be a non-negative integer.")
  }
  n_rlrt_sim <- as.integer(n_rlrt_sim)
  if (test == "rlrt" && n_rlrt_sim == 0L) {
    stop("test = 'rlrt' requires n_rlrt_sim > 0; use test = 'lrt' with n_rlrt_sim = 0 for asymptotic LRT.")
  }

  Y_raw <- as.matrix(MeDuSA_obj@ExpProfile_bulk)
  Z_raw <- as.matrix(MeDuSA_obj@ExpProfile_cell)
  X <- reduce_full_rank_X(as.matrix(MeDuSA_obj@covariates))

  # Center before SD so large baseline offsets (e.g., 1e13 + 1:6) and small units both scale safely
  is_nonconst_col <- function(v) {
    if (!all(is.finite(v))) return(FALSE)
    vc <- v - mean(v)
    s <- stats::sd(vc)
    m <- max(abs(v))
    is.finite(s) && s > 0 && s > 100 * .Machine$double.eps * max(m, 1e-300)
  }
  scale_cols_safe <- function(M) {
    out <- matrix(0, nrow = nrow(M), ncol = ncol(M), dimnames = dimnames(M))
    for (j in seq_len(ncol(M))) {
      v <- M[, j]
      vc <- v - mean(v)
      sc <- stats::sd(vc)
      out[, j] <- vc / sc
    }
    out
  }

  valid_cells <- apply(Z_raw, 2, is_nonconst_col)
  if (sum(valid_cells) < 1L) {
    stop("No reference cell has non-zero expression variance across marker genes.")
  }
  rancmp <- scale_cols_safe(Z_raw[, valid_cells, drop = FALSE])

  valid_bulks <- apply(Y_raw, 2, is_nonconst_col)
  Y <- matrix(0, nrow = nrow(Y_raw), ncol = ncol(Y_raw), dimnames = dimnames(Y_raw))
  if (any(valid_bulks)) {
    Y[, valid_bulks] <- scale_cols_safe(Y_raw[, valid_bulks, drop = FALSE])
  }

  # Check whether standardized reference lies completely inside col(X) (zero residual covariance)
  cn_x <- sqrt(colSums(X^2))
  cn_x[cn_x == 0] <- 1.0
  qrX <- qr(sweep(X, 2L, cn_x, "/"), tol = 1e-10)
  Qx <- qr.Q(qrX)[, seq_len(qrX$rank), drop = FALSE]
  res_ref_norm2 <- sum((rancmp - Qx %*% crossprod(Qx, rancmp))^2)
  raw_ref_norm2 <- sum(rancmp^2)
  ref_collinear_X <- (res_ref_norm2 <= 1e-12 * max(raw_ref_norm2, 1e-300))

  if (ref_collinear_X) {
    N_b <- ncol(Y_raw)
    var_exp        <- rep(NA_real_, N_b)
    lrt_val        <- ifelse(valid_bulks, 0.0, NA_real_)
    pval_lrt_asymp <- ifelse(valid_bulks, 1.0, NA_real_)
    pval_rlrt      <- if (n_rlrt_sim > 0L) ifelse(valid_bulks, 1.0, NA_real_) else rep(NA_real_, N_b)
    pval_lrt_use   <- if (n_rlrt_sim > 0L) pval_rlrt else pval_lrt_asymp
    wald_val       <- rep(NA_real_, N_b)
    pval_wald      <- rep(NA_real_, N_b)
    wald_ident     <- rep(FALSE, N_b)
  } else {
    # Precompute standardized A = Z_std Z_std^T / c and eigendecompose ONCE across all samples
    A <- tcrossprod(rancmp) / ncol(rancmp)
    A <- 0.5 * (A + t(A))
    eig <- eigen(A, symmetric = TRUE)
    U <- eig$vectors
    lam <- pmax(eig$values, 0.0)

    Y_t <- crossprod(U, Y)
    X_t <- crossprod(U, X)

    res <- spectral_var_explain_cpp(Y_t, X_t, lam,
                                    n_rlrt_sim = n_rlrt_sim,
                                    seed = as.integer(seed))

    lrt_val        <- as.numeric(res$lrt)
    pval_lrt_asymp <- ifelse(is.finite(lrt_val) & lrt_val > 0,
                             0.5 * stats::pchisq(lrt_val, df = 1, lower.tail = FALSE),
                             ifelse(is.finite(lrt_val), 1.0, NA_real_))
    pval_rlrt      <- if (n_rlrt_sim > 0L) as.numeric(res$pval_rlrt) else rep(NA_real_, length(lrt_val))
    pval_lrt_use   <- if (n_rlrt_sim > 0L) pval_rlrt else pval_lrt_asymp
    wald_val       <- as.numeric(res$wald)
    wald_ident     <- as.logical(res$wald_identifiable)
    pval_wald      <- ifelse(is.finite(wald_val) & wald_val > 0,
                             0.5 * stats::pchisq(wald_val, df = 1, lower.tail = FALSE),
                             ifelse(is.finite(wald_val), 1.0, NA_real_))
    var_exp        <- as.numeric(res$var_exp)

    # Mask degenerate/constant bulk samples cleanly
    var_exp[!valid_bulks]        <- NA_real_
    lrt_val[!valid_bulks]        <- NA_real_
    pval_rlrt[!valid_bulks]      <- NA_real_
    pval_lrt_use[!valid_bulks]   <- NA_real_
    pval_lrt_asymp[!valid_bulks] <- NA_real_
    wald_val[!valid_bulks]       <- NA_real_
    pval_wald[!valid_bulks]      <- NA_real_
    wald_ident[!valid_bulks]     <- FALSE
  }

  s_names <- colnames(Y_raw)
  names(var_exp) <- names(lrt_val) <- names(pval_rlrt) <- names(pval_lrt_use) <-
    names(pval_lrt_asymp) <- names(wald_val) <- names(pval_wald) <- names(wald_ident) <- s_names

  # Preserve ALL statistics regardless of display preference
  MeDuSA_obj@VarianceExplain$VarExplain <- var_exp
  MeDuSA_obj@VarianceExplain$LRT_VarExplain <- lrt_val
  MeDuSA_obj@VarianceExplain$Pval_RLRT <- pval_rlrt
  MeDuSA_obj@VarianceExplain$Pval_LRT <- pval_lrt_use
  MeDuSA_obj@VarianceExplain$Pval_LRT_asymp <- pval_lrt_asymp
  MeDuSA_obj@VarianceExplain$Wald_VarExplain <- wald_val
  MeDuSA_obj@VarianceExplain$Pval_Wald_approx <- pval_wald
  MeDuSA_obj@VarianceExplain$Wald_Identifiable <- wald_ident
  MeDuSA_obj@VarianceExplain$ModelScope <- "standardized_unweighted_independent_cell_reference_PVE"

  if (test %in% c("rlrt", "lrt")) {
    MeDuSA_obj@VarianceExplain$Chi_VarExplain <- lrt_val
    MeDuSA_obj@VarianceExplain$Pval_VarExplain <- pval_lrt_use
  } else {
    MeDuSA_obj@VarianceExplain$Chi_VarExplain <- wald_val
    MeDuSA_obj@VarianceExplain$Pval_VarExplain <- pval_wald
  }
  MeDuSA_obj
}
