################################################################################
## MANOVA_Pro v2.0: Polynomial / Centered-Kernel MANOVA with Exact
## Sample-Level or Exact-Operator Gene-Matching Permutation Calibration
################################################################################

#' Local deterministic Fisher-Yates permutation generator (isolates caller RNG
#' including Box-Muller normal cache)
#' @keywords internal
.make_local_perm_rng <- function(seed) {
  s <- as.numeric(seed)
  if (length(s) != 1L || !is.finite(s)) {
    stop("'seed' must be a finite numeric scalar.")
  }
  mod <- 2147483647
  state <- (abs(floor(s)) %% (mod - 1)) + 1
  for (k in 1:8) state <- (state * 48271) %% mod
  function(n) {
    idx <- seq_len(n)
    if (n <= 1L) return(idx)
    for (i in seq.int(n, 2L, by = -1L)) {
      lim <- (mod - 1) - ((mod - 1) %% i)
      repeat {
        state <<- (state * 48271) %% mod
        u <- state - 1
        if (u < lim) break
      }
      j <- as.integer(u %% i) + 1L
      tmp <- idx[i]
      idx[i] <- idx[j]
      idx[j] <- tmp
    }
    idx
  }
}

#' Build state basis matrix (1D orthogonal polynomials or centered d-D kernel eigenbasis)
#' Retains complete tied eigenspaces so MANOVA is strictly invariant to state ordering.
#' @keywords internal
.build_manova_basis <- function(MeDuSA_obj, degree) {
  TimeBin <- MeDuSA_obj@Estimation$TimeBin
  StateCoords <- MeDuSA_obj@Estimation$StateCoords
  mi <- MeDuSA_obj@Estimation$ModelInfo
  M <- nrow(MeDuSA_obj@Estimation$cell_state_abundance)
  if (length(degree) != 1L || !is.finite(degree)) {
    stop("'degree' must be a positive integer.")
  }
  deg <- min(as.integer(degree), M - 1L)
  if (is.na(deg) || deg < 1L) {
    stop("'degree' must be >= 1 and at most the number of cell states - 1.")
  }

  use_custom_dist <- isTRUE(mi$has_custom_dist) && !is.null(mi$D_bin)
  if (!use_custom_dist && !is.null(TimeBin) && length(unique(TimeBin)) > deg) {
    return(stats::poly(as.numeric(TimeBin), degree = deg))
  }

  D_bin <- mi$D_bin
  if (is.null(D_bin) && !is.null(StateCoords)) {
    D_bin <- as.matrix(stats::dist(StateCoords))
    D_bin <- D_bin / max(D_bin, 1e-12)
  }
  if (is.null(D_bin)) {
    return(stats::poly(seq_len(M), degree = deg))
  }

  K <- exp(-0.5 * (D_bin / 0.25)^2)
  K <- 0.5 * (K + t(K))
  # Center kernel H K H where H = I - 1 1^T / M so every retained mode has mean 0
  rm_k <- rowMeans(K)
  K_c <- K - outer(rm_k, rm_k, "+") + mean(K)
  K_c <- 0.5 * (K_c + t(K_c))
  eig <- eigen(K_c, symmetric = TRUE)
  keep <- which(eig$values > 1e-10 * max(eig$values[1L], 1e-12))
  k_use <- min(deg, length(keep))
  if (k_use < 1L) stop("Could not construct a non-constant spatial/manifold basis.")
  # Retain complete tied eigenspaces so MANOVA is invariant to state reordering
  tol_eig <- 1e-8 * max(eig$values[keep[1L]], 1e-12)
  while (k_use < length(keep) &&
         abs(eig$values[keep[k_use + 1L]] - eig$values[keep[k_use]]) <= tol_eig) {
    k_use <- k_use + 1L
  }
  eig$vectors[, keep[seq_len(k_use)], drop = FALSE]
}

#' Extract scale-invariant, label-independent full-rank MANOVA response basis
#' @keywords internal
.prepare_manova_response <- function(abundance_mat, basis_mat, condition,
                                     include_intercept = FALSE) {
  ok_s <- apply(abundance_mat, 2, function(col) all(is.finite(col)))
  if (sum(ok_s) < 3L) {
    stop("Fewer than 3 finite bulk samples available for MANOVA.")
  }
  ab_use <- abundance_mat[, ok_s, drop = FALSE]
  cond_use <- droplevels(as.factor(condition[ok_s]))
  if (nlevels(cond_use) < 2L) {
    stop("Fewer than 2 biological condition groups remain among finite samples.")
  }
  df_resid <- sum(ok_s) - nlevels(cond_use)
  if (df_resid < 1L) {
    stop("No residual degrees of freedom available for MANOVA.")
  }

  # Center across samples BEFORE fitting lm() to eliminate cancellation roundoff from shared baseline
  ab_c <- ab_use - rowMeans(ab_use)
  max_ab_c <- max(abs(ab_c))
  ref_scale <- max(abs(ab_use))
  if (!is.finite(max_ab_c) || max_ab_c == 0 || max_ab_c <= 100 * .Machine$double.eps * ref_scale) {
    return(list(constant = TRUE, ok_s = ok_s, cond_use = cond_use, U_cf = NULL, rk = 0L))
  }

  fit_lm <- stats::lm(ab_c ~ basis_mat)
  cf_c <- t(stats::coef(fit_lm))
  if (!isTRUE(include_intercept)) {
    cf_c <- cf_c[, -1, drop = FALSE]
  }
  cf_c <- scale(cf_c, center = TRUE, scale = FALSE)
  max_abs_cf <- max(abs(cf_c))
  if (!is.finite(max_abs_cf) || max_abs_cf == 0 || max_abs_cf <= 100 * .Machine$double.eps * max_ab_c) {
    return(list(constant = TRUE, ok_s = ok_s, cond_use = cond_use, U_cf = NULL, rk = 0L))
  }

  # Label-independent, unit-invariant SVD column reduction
  sv <- svd(cf_c / max_abs_cf)
  tol_sv <- max(dim(cf_c)) * .Machine$double.eps * sv$d[1L]
  rk <- sum(sv$d > tol_sv)
  if (rk < 1L) {
    return(list(constant = TRUE, ok_s = ok_s, cond_use = cond_use, U_cf = NULL, rk = 0L))
  }
  if (df_resid < rk) {
    stop(sprintf("Insufficient residual degrees of freedom (%d) for %d independent basis coefficient(s).",
                 df_resid, rk))
  }
  U_cf <- sv$u[, seq_len(rk), drop = FALSE]
  colnames(U_cf) <- paste0("coef", seq_len(rk))
  list(constant = FALSE, ok_s = ok_s, cond_use = cond_use, U_cf = U_cf, rk = rk)
}

#' Compute exact Pillai-trace MANOVA statistics directly from orthonormal centered U_cf
#' Because U_cf^T U_cf = I_p and 1^T U_cf = 0, T = I_p, H = U_cf^T P_g U_cf,
#' and Pillai's trace V = tr(H) = sum_g ||S_g||^2 / n_g is exact, fast, and
#' handles exact group separation cleanly without inverting singular E = I - H.
#' @keywords internal
.eval_manova_from_U <- function(U_cf, cond_use) {
  p <- ncol(U_cf)
  n_obs <- nrow(U_cf)
  k <- nlevels(cond_use)
  df_h <- k - 1.0
  df_e <- n_obs - k
  s <- min(p, df_h)
  m <- (abs(p - df_h) - 1.0) / 2.0
  n <- (df_e - p - 1.0) / 2.0
  num_df <- s * (2.0 * m + s + 1.0)
  den_df <- s * (2.0 * n + s + 1.0)

  g_sums <- rowsum(U_cf, cond_use, reorder = TRUE)
  g_cnts <- as.numeric(tabulate(cond_use, nbins = k))
  V <- sum(rowSums(g_sums^2) / g_cnts)
  V <- min(max(V, 0.0), s)

  if (V >= s - 1e-12 * s) {
    f_val <- Inf
    p_val <- 0.0
  } else {
    f_val <- (den_df / num_df) * (V / (s - V))
    p_val <- stats::pf(f_val, df1 = num_df, df2 = den_df, lower.tail = FALSE)
  }

  c(
    Df = df_h,
    Pillai = if (p == 1L) NA_real_ else V,
    `approx F` = f_val,
    `num Df` = num_df,
    `den Df` = den_df,
    `Pr(>F)` = p_val
  )
}

#' Compute Pillai-trace MANOVA statistics from abundance matrix and condition
#' @keywords internal
.compute_manova_stats <- function(abundance_mat, basis_mat, condition,
                                  include_intercept = FALSE) {
  prep <- .prepare_manova_response(
    abundance_mat, basis_mat, condition,
    include_intercept = include_intercept
  )
  if (isTRUE(prep$constant)) {
    return(c(Df = NA_real_, Pillai = 0.0, `approx F` = 0.0,
             `num Df` = NA_real_, `den Df` = NA_real_, `Pr(>F)` = 1.0))
  }
  .eval_manova_from_U(prep$U_cf, prep$cond_use)
}

#' Validate and align a named or positional sample vector to sample_ids
#' @keywords internal
.align_sample_vector <- function(vec, sample_ids, n_samples, arg_name) {
  if (!is.null(names(vec)) && !is.null(sample_ids)) {
    nms <- names(vec)
    if (any(is.na(nms)) || any(!nzchar(nms)) || anyDuplicated(nms)) {
      stop(sprintf("Named '%s' must have unique, non-missing, non-empty sample names.", arg_name))
    }
    missing_s <- setdiff(sample_ids, nms)
    if (length(missing_s) > 0L) {
      stop(sprintf("Named '%s' is missing sample IDs present in MeDuSA_obj.", arg_name))
    }
    vec <- vec[sample_ids]
  } else if (length(vec) != n_samples) {
    stop(sprintf("The number of bulk samples does not match the length of '%s'.", arg_name))
  }
  if (any(is.na(vec))) {
    stop(sprintf("'%s' contains NA values.", arg_name))
  }
  vec
}

#' MANOVA-PRo: Group Comparison of Cell-State Abundance with Calibrated Permutations
#'
#' Combines multivariate analysis of variance (MANOVA) with orthogonal polynomial
#' (1D) or centered kernel-eigenfunction (multi-D) regression to test whether
#' cell-state abundance distributions differ across biological conditions.
#'
#' Note that by default (\code{include_intercept = FALSE}), tests compare the
#' shape/trajectory distribution across cell states rather than overall total
#' abundance; set \code{include_intercept = TRUE} to include overall level shifts
#' for non-fractional abundance estimates.
#'
#' @param MeDuSA_obj A \code{\linkS4class{MeDuSA_Object}} returned by
#'   \code{\link{MeDuSA}}.
#' @param degree Integer polynomial degree (1D) or number of centered
#'   manifold basis modes (default 3). When a kernel eigenspace has tied
#'   eigenvalues, the full tied eigenspace is retained so inference is invariant
#'   to state ordering.
#' @param condition Factor or character vector of group labels matching the
#'   columns of \code{MeDuSA_obj@Estimation$cell_state_abundance}. If named,
#'   names must be unique and non-missing, and labels are aligned strictly by
#'   sample names.
#' @param n_perm Non-negative integer number of permutations (default 0 returns
#'   parametric MANOVA only; set \code{n_perm = 1000} for calibrated inference).
#' @param perm_method Permutation null to evaluate when \code{n_perm > 0}:
#'   \itemize{
#'     \item \code{"sample"} (default): finite-sample group-label permutation
#'       across bulk samples (optionally stratified within \code{blocks}),
#'       providing exact Type-I error control under exchangeability of samples
#'       within blocks.
#'     \item \code{"gene"}: reference-to-bulk gene-matching permutation test
#'       (Song et al. 2023) evaluating the exact same deconvolution operator on
#'       the identity and every row-permuted bulk matrix (with Freedman-Lane
#'       OLS covariate residualization when \code{ncol(covariates) > 1}). This
#'       evaluates a gene-exchangeability null (unequal gene weights are not
#'       re-equalized by raw gene shuffling); for group-difference inference,
#'       prefer \code{perm_method = "sample"}.
#'   }
#' @param blocks Optional stratification/blocking factor (same length or unique
#'   sample names matching \code{condition}) restricting sample-label
#'   permutations within blocks (e.g., donors or batches) for
#'   \code{perm_method = "sample"}.
#' @param include_intercept Logical; whether to include the regression intercept
#'   in MANOVA (default FALSE).
#' @param ncpu Number of CPU cores for parallel gene permutations (default 1).
#' @param seed Random seed for reproducible permutations (uses an independent
#'   local permutation-index generator; \code{perm_method = "sample"} never mutates
#'   caller RNG state or Box-Muller cache).
#'
#' @return A named numeric vector containing parametric MANOVA statistics
#'   (\code{Df}, \code{Pillai}, \code{approx F}, \code{num Df}, \code{den Df},
#'   \code{Pr(>F)}), plus \code{Obs_F_used}, \code{Perm_Pval},
#'   \code{Null_F_median}, \code{Exceed_Count}, \code{N_Perm_Req},
#'   \code{N_Perm_Valid}, and \code{N_Perm_Failed} when \code{n_perm > 0}.
#' @export
MANOVA_Pro <- function(MeDuSA_obj,
                       degree = 3,
                       condition = NULL,
                       n_perm = 0L,
                       perm_method = c("sample", "gene"),
                       blocks = NULL,
                       include_intercept = FALSE,
                       ncpu = 1L,
                       seed = 42L) {
  perm_method <- match.arg(perm_method)
  if (!methods::is(MeDuSA_obj, "MeDuSA_Object")) {
    stop("Please input a valid MeDuSA_Object.")
  }
  if (is.null(condition)) {
    stop("Please provide the biological condition for each sample.")
  }
  if (is.null(degree)) {
    stop("Please input the polynomial degree.")
  }
  if (length(n_perm) != 1L || !is.numeric(n_perm) || !is.finite(n_perm) ||
      n_perm < 0 || n_perm != floor(n_perm) || n_perm > .Machine$integer.max) {
    stop("'n_perm' must be a non-negative integer.")
  }
  n_perm <- as.integer(n_perm)

  abundance_estimate <- as.matrix(MeDuSA_obj@Estimation$cell_state_abundance)
  sample_ids <- colnames(abundance_estimate)
  n_samples <- ncol(abundance_estimate)

  condition <- .align_sample_vector(condition, sample_ids, n_samples, "condition")
  condition <- droplevels(as.factor(condition))
  if (nlevels(condition) < 2L) {
    stop("'condition' must contain at least 2 groups.")
  }

  if (!is.null(blocks)) {
    blocks <- .align_sample_vector(blocks, sample_ids, n_samples, "blocks")
    blocks <- as.factor(blocks)
  }

  basis_mat <- .build_manova_basis(MeDuSA_obj, degree = degree)
  obs_prep <- .prepare_manova_response(
    abundance_estimate, basis_mat, condition,
    include_intercept = include_intercept
  )
  obs_stats <- if (isTRUE(obs_prep$constant)) {
    c(Df = NA_real_, Pillai = 0.0, `approx F` = 0.0,
      `num Df` = NA_real_, `den Df` = NA_real_, `Pr(>F)` = 1.0)
  } else {
    .eval_manova_from_U(obs_prep$U_cf, obs_prep$cond_use)
  }

  if (n_perm <= 0L) {
    return(obs_stats)
  }

  perm_rng <- .make_local_perm_rng(seed)

  summarize_perm <- function(perm_F, obs_F_used, mode_label) {
    is_valid <- !is.na(perm_F) & !is.nan(perm_F) &
      (is.finite(perm_F) | (is.infinite(perm_F) & perm_F > 0))
    n_valid <- sum(is_valid)
    n_fail <- n_perm - n_valid
    perm_valid <- perm_F[is_valid]
    obs_valid <- !is.na(obs_F_used) && !is.nan(obs_F_used) &&
      (is.finite(obs_F_used) || (is.infinite(obs_F_used) && obs_F_used > 0))

    exceed <- if (n_valid > 0L && obs_valid) {
      if (is.infinite(obs_F_used) && obs_F_used > 0) {
        sum(is.infinite(perm_valid) & perm_valid > 0)
      } else {
        tol_F <- 1e-12 * max(1.0, abs(obs_F_used))
        sum(perm_valid >= obs_F_used - tol_F)
      }
    } else {
      NA_real_
    }

    perm_pval <- if (obs_valid && n_valid > 0L && (n_fail / n_perm) <= 0.1) {
      (1.0 + exceed) / (1.0 + n_valid)
    } else {
      warning(sprintf("MANOVA_Pro: %d / %d %s permutations failed (>10%%); returning Perm_Pval = NA.",
                      n_fail, n_perm, mode_label))
      NA_real_
    }

    c(
      obs_stats,
      Obs_F_used = obs_F_used,
      Perm_Pval = perm_pval,
      Null_F_median = if (n_valid > 0L) stats::median(perm_valid) else NA_real_,
      Exceed_Count = exceed,
      N_Perm_Req = n_perm,
      N_Perm_Valid = n_valid,
      N_Perm_Failed = n_fail
    )
  }

  # ============================================================================
  # Mode 1: Exact Sample-Label Permutation (default; exact under exchangeability)
  # ============================================================================
  if (perm_method == "sample") {
    cond_use <- obs_prep$cond_use
    blk_use <- if (!is.null(blocks)) droplevels(blocks[obs_prep$ok_s]) else NULL
    obs_F_used <- unname(obs_stats["approx F"])

    if (isTRUE(obs_prep$constant)) {
      return(summarize_perm(rep(0.0, n_perm), 0.0, "sample"))
    }

    U_cf <- obs_prep$U_cf
    eval_cond_F <- function(c_vec) {
      val <- tryCatch(
        unname(.eval_manova_from_U(U_cf, c_vec)["approx F"]),
        error = function(e) NA_real_
      )
      if (length(val) != 1L || !is.numeric(val)) NA_real_ else as.numeric(val)
    }

    perm_F <- numeric(n_perm)
    n_s <- length(cond_use)
    blk_groups <- if (!is.null(blk_use)) split(seq_len(n_s), blk_use) else NULL
    for (b in seq_len(n_perm)) {
      if (is.null(blk_groups)) {
        c_perm <- cond_use[perm_rng(n_s)]
      } else {
        idx_p <- seq_len(n_s)
        for (g_idx in blk_groups) {
          if (length(g_idx) > 1L) idx_p[g_idx] <- g_idx[perm_rng(length(g_idx))]
        }
        c_perm <- cond_use[idx_p]
      }
      perm_F[b] <- eval_cond_F(c_perm)
    }

    return(summarize_perm(perm_F, obs_F_used, "sample"))
  }

  # ============================================================================
  # Mode 2: Exact-Operator Gene-Matching Permutation
  # ============================================================================
  Y <- MeDuSA_obj@ExpProfile_bulk
  Z <- MeDuSA_obj@ExpProfile_cell
  X <- MeDuSA_obj@covariates
  mi <- MeDuSA_obj@Estimation$ModelInfo
  if (nrow(Y) == 0L || nrow(Z) == 0L || is.null(mi) || is.null(mi$cell_state)) {
    stop("MeDuSA_obj lacks required fit metadata (ExpProfile_bulk, ExpProfile_cell, ModelInfo$cell_state) for gene permutation.")
  }

  state_names <- mi$state_names
  cell_state  <- mi$cell_state
  TimeBin     <- MeDuSA_obj@Estimation$TimeBin
  D_bin       <- mi$D_bin
  E_bin       <- .fast_group_means(Z, cell_state, group_order = state_names)

  # Exact post-processing parity with original fit
  do_smooth <- isTRUE(mi$smooth)
  S_smooth  <- mi$smoother_mat
  if (do_smooth && is.null(S_smooth)) {
    sm_m <- if (!is.null(mi$smoothMethod)) mi$smoothMethod else "loess"
    if (is.null(TimeBin) && sm_m == "loess") sm_m <- "kernel"
    S_smooth <- build_smoother_matrix(
      M = length(state_names), smoothMethod = sm_m,
      neighbor = if (!is.null(mi$neighbor)) mi$neighbor else 5L,
      span = if (!is.null(mi$span)) mi$span else 0.35,
      TimeBin = TimeBin, D_bin = D_bin
    )
  }
  do_frac <- isTRUE(mi$fractional)
  nm      <- if (!is.null(mi$normMethod)) mi$normMethod else "truncate"
  zp      <- if (!is.null(mi$zeroPolicy)) mi$zeroPolicy else "na"

  # Freedman-Lane covariate residualization with column-equilibrated QR matching reduce_full_rank_X
  has_non_intercept_X <- ncol(X) > 1L
  if (has_non_intercept_X) {
    warning("Gene permutation with non-intercept covariates X uses Freedman-Lane residual shuffling; for exact group-difference testing, prefer perm_method = 'sample'.")
    X_mat <- as.matrix(X)
    cn <- sqrt(colSums(X_mat^2))
    cn[cn == 0] <- 1.0
    qrX <- qr(sweep(X_mat, 2L, cn, "/"), tol = 1e-10)
    Qx <- qr.Q(qrX)[, seq_len(qrX$rank), drop = FALSE]
    Y_hat_X <- Qx %*% crossprod(Qx, Y)
    Y_res_X <- Y - Y_hat_X
  }

  model_name <- if (!is.null(mi$model)) mi$model else "lmm_gls"
  gw_name    <- if (!is.null(mi$geneWeight)) mi$geneWeight else "none"
  db_name    <- if (!is.null(mi$densityBalance)) mi$densityBalance else "none"

  # Exact same operator applied to BOTH identity Y and every permuted Y_perm
  eval_Y_F <- function(Y_mat) {
    fit_p <- tryCatch(
      if (model_name == "lmm_gls") {
        Decov_lmm_gls(
          bulk = Y_mat, ExpCell = Z, ExpBin = E_bin, covariates = X,
          cell_trajectory = mi$cell_trajectory, cell_state = cell_state,
          CAR = isTRUE(mi$CAR),
          phi = if (!is.null(mi$phi_grid)) mi$phi_grid else seq(0.1, 0.9, by = 0.1),
          car_bw = if (!is.null(mi$car_bw)) mi$car_bw else 1.0,
          car_zero_diag = isTRUE(mi$car_zero_diag),
          geneWeight = gw_name, densityBalance = db_name
        )
      } else {
        Decov_gp(
          bulk = Y_mat, ExpCell = Z, ExpBin = E_bin, covariates = X,
          cell_state = cell_state, state_names = state_names, D_bin = D_bin,
          mode = model_name,
          kernel = if (!is.null(mi$kernel)) mi$kernel else "exp",
          deshrink = isTRUE(mi$deshrink),
          ell_grid = if (!is.null(mi$ell_grid)) mi$ell_grid else c(0.06, 0.12, 0.22, 0.40),
          alpha_het_grid = if (!is.null(mi$alpha_het_grid)) mi$alpha_het_grid else c(0.0, 0.05, 0.25, 1.0, 4.0),
          geneWeight = gw_name, densityBalance = db_name
        )
      },
      error = function(e) NULL
    )
    if (is.null(fit_p)) return(NA_real_)
    ab <- fit_p$abundance
    if (do_smooth && !is.null(S_smooth)) {
      ab <- smooth_abundance(ab, smoother_mat = S_smooth)
    }
    if (do_frac) {
      ab <- normalize_abundance(ab, method = nm, zeroPolicy = zp)
    }
    val <- tryCatch(
      unname(.compute_manova_stats(ab, basis_mat, condition,
                                   include_intercept = include_intercept)["approx F"]),
      error = function(e) NA_real_
    )
    if (length(val) != 1L || !is.numeric(val)) NA_real_ else as.numeric(val)
  }

  # Evaluate identity directly through the exact same operator as permutations
  obs_F_used <- eval_Y_F(Y)

  perm_orders <- lapply(seq_len(n_perm), function(b) perm_rng(nrow(Y)))
  ncpu_det <- parallel::detectCores(logical = FALSE)
  if (is.na(ncpu_det) || ncpu_det < 1L) ncpu_det <- 1L
  ncpu_use <- min(max(1L, as.integer(ncpu)), ncpu_det)

  run_perm <- function(idx_vec) {
    Y_perm <- if (has_non_intercept_X) {
      Y_hat_X + Y_res_X[idx_vec, , drop = FALSE]
    } else {
      Y[idx_vec, , drop = FALSE]
    }
    rownames(Y_perm) <- rownames(Y)
    eval_Y_F(Y_perm)
  }

  if (ncpu_use > 1L && .Platform$OS.type == "unix") {
    perm_F <- vapply(
      parallel::mclapply(perm_orders, run_perm, mc.cores = ncpu_use),
      function(x) if (is.numeric(x) && length(x) == 1L) as.numeric(x) else NA_real_,
      numeric(1)
    )
  } else {
    perm_F <- vapply(perm_orders, run_perm, numeric(1))
  }

  summarize_perm(perm_F, obs_F_used, "gene")
}
