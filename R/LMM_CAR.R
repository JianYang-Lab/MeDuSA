################################################################################
## Core Deconvolution Engines for MeDuSA v2.0:
##   1. Exact Error-Contrast Spectral 1D REML + Adaptive Woodbury CAR + FWL-GLS
##   2. Two-Component GP-BLUP (signal GP + within-state cell heterogeneity)
##   3. REML-Calibrated Non-Negative GP-MAP+ (consistent Henderson QP via NNLS)
################################################################################

#' Compute linearity-preserving gene heteroscedasticity weights
#' Multiplying row g of (y, X, Z, E_bin) by w_g preserves y = Z w + X alpha + e
#' while specifying working residual variance proportional to w_g^-2.
#' @keywords internal
compute_gene_weights <- function(ExpBin, geneWeight = c("sqrt", "none", "mean", "sd")) {
  geneWeight <- match.arg(geneWeight)
  G <- nrow(ExpBin)
  if (geneWeight == "none") return(rep(1.0, G))
  g_mean <- rowMeans(ExpBin)
  pos_mean <- pmax(g_mean, 0.0)
  c0_m <- max(stats::median(pos_mean), 0.0) * 0.1 + 1e-6
  if (geneWeight == "sqrt") {
    w <- 1.0 / sqrt(pos_mean + c0_m)
  } else if (geneWeight == "mean") {
    w <- 1.0 / (pos_mean + c0_m)
  } else {
    if (ncol(ExpBin) < 2L) {
      warning("geneWeight = 'sd' requires >= 2 states; falling back to 'sqrt'.")
      w <- 1.0 / sqrt(pos_mean + c0_m)
    } else {
      g_sd <- apply(ExpBin, 1, stats::sd)
      g_sd[!is.finite(g_sd)] <- 0.0
      c0_sd <- max(stats::median(g_sd), 0.0) * 0.1 + 1e-6
      w <- 1.0 / (pmax(g_sd, 0.0) + c0_sd)
    }
  }
  if (any(!is.finite(w)) || any(w <= 0.0)) {
    stop("Computed non-finite or non-positive gene weights.")
  }
  w / mean(w)
}

#' Build validated PSD state kernel matrix from normalized distance matrix D_bin
#' Supports 'exp', 'matern32', 'rbf', and guaranteed-PSD graph 'diffusion' kernel.
#' Checks spectrum and projects materially indefinite kernels to PSD cone so REML,
#' BLUP, and MAP share one identical valid prior covariance K_eff.
#' @keywords internal
make_kernel_matrix <- function(D_bin, ell, kernel = c("exp", "matern32", "rbf", "diffusion"),
                               min_eig_jitter = 0.0) {
  kernel <- match.arg(kernel)
  if (!is.finite(ell) || ell <= 0.0) stop("Kernel lengthscale 'ell' must be strictly positive.")
  M <- nrow(D_bin)
  if (M == 1L) {
    K <- matrix(1.0, 1L, 1L, dimnames = dimnames(D_bin))
    attr(K, "projected") <- FALSE
    attr(K, "min_eig_raw") <- 1.0
    return(K)
  }

  if (kernel == "diffusion") {
    # Guaranteed PSD graph diffusion kernel: K = exp(-t * L_sym), normalized to unit diagonal
    pos_d <- D_bin[D_bin > 0]
    if (length(pos_d) == 0L) {
      K <- matrix(1.0, M, M, dimnames = dimnames(D_bin))
      attr(K, "projected") <- FALSE
      attr(K, "min_eig_raw") <- 0.0
      return(K)
    }
    bw <- max(stats::median(pos_d), 1e-4)
    W <- exp(-D_bin / bw)
    diag(W) <- 0.0
    deg <- rowSums(W)
    inv_sqrt_d <- ifelse(deg > 1e-12, 1.0 / sqrt(deg), 0.0)
    L_sym <- diag(M) - (W * outer(inv_sqrt_d, inv_sqrt_d))
    L_sym <- 0.5 * (L_sym + t(L_sym))
    eig_L <- eigen(L_sym, symmetric = TRUE)
    lam_L <- pmax(eig_L$values, 0.0)
    t_diff <- ell * 5.0
    K <- eig_L$vectors %*% (exp(-t_diff * lam_L) * t(eig_L$vectors))
    K <- 0.5 * (K + t(K))
    d_k <- sqrt(pmax(diag(K), 1e-12))
    K <- K / outer(d_k, d_k)
    K <- 0.5 * (K + t(K))
    attr(K, "projected") <- FALSE
    attr(K, "min_eig_raw") <- min(exp(-t_diff * lam_L))
    return(K)
  }

  r <- D_bin / max(ell, 1e-6)
  if (kernel == "exp") {
    K <- exp(-r)
  } else if (kernel == "matern32") {
    s3 <- sqrt(3) * r
    K <- (1.0 + s3) * exp(-s3)
  } else {
    K <- exp(-0.5 * r^2)
  }
  K <- 0.5 * (K + t(K))

  # Spectral PSD verification for graph/geodesic kernels
  eig_K <- eigen(K, symmetric = TRUE)
  lam_max <- max(eig_K$values)
  lam_min <- min(eig_K$values)
  projected <- FALSE
  if (lam_min < 0.0) {
    if (lam_min < -1e-7 * max(lam_max, 1.0)) {
      warning(sprintf(
        "Distance matrix produced an indefinite '%s' kernel at ell=%.4g (min eig = %.4g); projecting onto PSD cone (consider kernel = 'diffusion' for general graphs).",
        kernel, ell, lam_min
      ))
      projected <- TRUE
    }
    lam_clip <- pmax(eig_K$values, 0.0)
    K <- eig_K$vectors %*% (lam_clip * t(eig_K$vectors))
    K <- 0.5 * (K + t(K))
    d_k <- sqrt(pmax(diag(K), 1e-12))
    K <- K / outer(d_k, d_k)
    K <- 0.5 * (K + t(K))
  }
  if (min_eig_jitter > 0.0) {
    K <- (1.0 - min_eig_jitter) * K + min_eig_jitter * diag(M)
    K <- 0.5 * (K + t(K))
  }
  attr(K, "projected") <- projected
  attr(K, "min_eig_raw") <- lam_min
  K
}

#' Adaptive low-rank Chebyshev-Nystrom factorization of 1D RBF CAR kernel
#' Uses exact diagonal h_i = sum_j Q_ij^2 for zero_diag = TRUE so the approximated
#' adjacency W_hat = Q Q^T - diag(h) has EXACT zero diagonal. Adaptively increases
#' rank r for narrow bandwidths or switches to exact dense representation when small.
#' @keywords internal
build_kernel_lowrank <- function(t_vec, ell = 1.0, zero_diag = FALSE, r_max = 60L,
                                 tol = 1e-12, diag_tol = 1e-3) {
  t_vec <- as.numeric(t_vec)
  c_n <- length(t_vec)
  t_min <- min(t_vec)
  t_max <- max(t_vec)
  if (t_max - t_min < 1e-12) {
    Q <- matrix(1.0, nrow = c_n, ncol = 1L)
    h <- rep(1.0, c_n)
    d_full <- rep(as.numeric(c_n), c_n)
    return(list(
      exact_dense = FALSE, Q = Q,
      d_base = if (zero_diag) pmax(d_full - h, 1e-8) else d_full,
      diag_shift = if (zero_diag) h else rep(0.0, c_n),
      max_diag_err = 0.0
    ))
  }

  try_rank <- function(r_try) {
    r <- min(as.integer(r_try), c_n)
    k_idx <- seq_len(r)
    knots <- 0.5 * (t_min + t_max) + 0.5 * (t_max - t_min) * cos((2 * k_idx - 1) * pi / (2 * r))
    D_cm <- outer(t_vec, knots, "-")
    K_cm <- exp(-0.5 * (D_cm / ell)^2)
    D_mm <- outer(knots, knots, "-")
    K_mm <- exp(-0.5 * (D_mm / ell)^2)
    eig <- eigen(0.5 * (K_mm + t(K_mm)), symmetric = TRUE)
    keep <- which(eig$values > tol * max(eig$values[1], 1e-15))
    Q <- K_cm %*% (eig$vectors[, keep, drop = FALSE] %*%
                     diag(1.0 / sqrt(eig$values[keep]), nrow = length(keep)))
    h <- rowSums(Q^2)
    max_err <- max(abs(1.0 - h))
    list(Q = Q, h = h, max_err = max_err)
  }

  # Adaptively increase Chebyshev rank for narrow kernels
  res <- try_rank(r_max)
  if (res$max_err > diag_tol && c_n > r_max) {
    for (r_next in c(120L, 240L)) {
      if (r_next > r_max) {
        res <- try_rank(min(r_next, c_n))
        if (res$max_err <= diag_tol) break
      }
    }
  }

  # If still inaccurate on narrow kernel and c_n is moderate, use exact dense W!
  if (res$max_err > diag_tol && c_n <= 1500L) {
    W <- exp(-0.5 * (outer(t_vec, t_vec, "-") / ell)^2)
    if (zero_diag) diag(W) <- 0.0
    return(list(exact_dense = TRUE, W = W, d_vec = rowSums(W), max_diag_err = 0.0))
  }
  if (res$max_err > diag_tol) {
    warning(sprintf(
      "Chebyshev-Nystrom CAR approximation at car_bw=%.4g has max diagonal error %.3g (consider larger car_bw).",
      ell, res$max_err
    ))
  }

  Q <- res$Q
  h <- res$h
  d_full <- as.vector(Q %*% colSums(Q))
  if (zero_diag) {
    # Exact zero-diagonal degree d_i = sum_j (QQ^T)_ij - (QQ^T)_ii and diag_shift = h_i
    list(exact_dense = FALSE, Q = Q, d_base = d_full - h, diag_shift = h, max_diag_err = res$max_err)
  } else {
    list(exact_dense = FALSE, Q = Q, d_base = d_full, diag_shift = rep(0.0, c_n), max_diag_err = res$max_err)
  }
}

#' Compute A(phi) = (1/c) Z (D - phi W)^-1 Z^T via exact dense or Woodbury identity
#' @keywords internal
compute_A_car_woodbury <- function(Z, lr, phi, cell_scale = NULL) {
  c_n <- ncol(Z)
  Z_use <- if (!is.null(cell_scale)) sweep(Z, 2, cell_scale, "*") else Z

  if (isTRUE(lr$exact_dense)) {
    Prec <- diag(lr$d_vec, c_n) - phi * lr$W
    Prec <- 0.5 * (Prec + t(Prec))
    chol_P <- tryCatch(chol(Prec), error = function(e) NULL)
    if (is.null(chol_P)) return(NULL)
    # Z_use %*% Prec^-1 %*% Z_use^T
    tmp <- forwardsolve(t(chol_P), t(Z_use))
    A <- crossprod(tmp) / c_n
    return(0.5 * (A + t(A)))
  }

  d_eff <- lr$d_base + phi * lr$diag_shift
  if (any(!is.finite(d_eff)) || any(d_eff <= 1e-10)) {
    return(NULL)
  }
  inv_d <- 1.0 / d_eff
  Z_sqrt <- sweep(Z_use, 2, sqrt(inv_d), "*")
  A_diag <- tcrossprod(Z_sqrt)
  if (abs(phi) < 1e-12) {
    A <- A_diag / c_n
    return(0.5 * (A + t(A)))
  }
  Q <- lr$Q
  invD_Q <- Q * inv_d
  M <- diag(ncol(Q)) - phi * crossprod(Q, invD_Q)
  eig_M <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
  if (min(eig_M$values) <= 1e-10 * max(eig_M$values[1], 1.0)) return(NULL)
  Z_invD_Q <- Z_use %*% invD_Q
  R_mat <- solve(M, t(Z_invD_Q))
  A <- (A_diag + phi * (Z_invD_Q %*% R_mat)) / c_n
  0.5 * (A + t(A))
}

#' Compute per-cell inverse-density scaling factor on covariance scale
#' Returns sqrt(w_c) where w_c is normalized to mean 1 so Z diag(w_c) Z^T / c
#' weights each cell's covariance contribution by w_c.
#' @keywords internal
compute_cell_density_scale <- function(cell_state, densityBalance = c("none", "sqrt", "inverse")) {
  densityBalance <- match.arg(densityBalance)
  c_n <- length(cell_state)
  if (densityBalance == "none") return(NULL)
  bc <- as.numeric(table(cell_state)[cell_state])
  w <- if (densityBalance == "sqrt") 1.0 / sqrt(bc) else 1.0 / bc
  w <- w / sum(w) * c_n
  sqrt(w)
}

#' Core Engine 1: Exact Error-Contrast Spectral LMM-GLS (with Adaptive Woodbury CAR)
#' @keywords internal
Decov_lmm_gls <- function(bulk, ExpCell, ExpBin, covariates, cell_trajectory,
                          cell_state = NULL, CAR = FALSE,
                          phi = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
                          car_bw = 1.0, car_zero_diag = FALSE,
                          geneWeight = "sqrt", densityBalance = "none",
                          seed = 42L) {
  bulk <- as.matrix(bulk)
  ExpCell <- as.matrix(ExpCell)
  ExpBin <- as.matrix(ExpBin)
  covariates <- reduce_full_rank_X(as.matrix(covariates))

  if (isTRUE(CAR) && (!is.finite(car_bw) || car_bw <= 0.0)) {
    stop("'car_bw' must be strictly positive.")
  }

  w_g <- compute_gene_weights(ExpBin, geneWeight)
  Y_w <- bulk * w_g
  Z_w <- ExpCell * w_g
  E_w <- ExpBin * w_g
  X_w <- reduce_full_rank_X(covariates * w_g)

  M <- ncol(E_w)
  N <- ncol(Y_w)
  c_n <- ncol(Z_w)

  c_scale <- if (!is.null(cell_state)) compute_cell_density_scale(cell_state, densityBalance) else NULL
  Z_use <- if (!is.null(c_scale)) sweep(Z_w, 2, c_scale, "*") else Z_w

  # Build candidate random-effect covariance matrices A_k (G x G)
  A_list <- list()
  cand_labels <- character(0)
  cand_families <- character(0)
  cand_phi_vals <- numeric(0)

  # Candidate 1: Independent-cell covariance (labeled distinctly as "indep")
  A_indep <- tcrossprod(Z_use) / c_n
  A_list[[1L]] <- 0.5 * (A_indep + t(A_indep))
  cand_labels <- c("indep")
  cand_families <- c("indep")
  cand_phi_vals <- c(0.0)

  if (isTRUE(CAR) && !is.null(cell_trajectory)) {
    phi_valid <- phi[is.finite(phi) & phi >= 0.0 & phi < 1.0]
    if (length(phi_valid) == 0L) stop("'phi' must contain finite values in [0, 1).")
    if (is.matrix(cell_trajectory) && ncol(cell_trajectory) > 1L) {
      # Multi-dimensional Nystrom landmarks with locally scoped RNG
      has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit({
        if (has_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
      }, add = TRUE)
      u_pts <- unique(cell_trajectory)
      r_lm <- min(60L, nrow(u_pts))
      if (r_lm < nrow(u_pts) && r_lm > 1L) {
        set.seed(seed)
        lm_pts <- stats::kmeans(cell_trajectory, centers = r_lm, iter.max = 30)$centers
      } else {
        lm_pts <- u_pts
      }
      D_cm <- sqrt(pmax(outer(rowSums(cell_trajectory^2), rowSums(lm_pts^2), "+") -
                          2 * tcrossprod(cell_trajectory, lm_pts), 0))
      D_mm <- as.matrix(stats::dist(lm_pts))
      K_cm <- exp(-0.5 * (D_cm / car_bw)^2)
      K_mm <- exp(-0.5 * (D_mm / car_bw)^2)
      eig_m <- eigen(0.5 * (K_mm + t(K_mm)), symmetric = TRUE)
      keep <- which(eig_m$values > 1e-10 * max(eig_m$values[1], 1e-15))
      Q <- K_cm %*% (eig_m$vectors[, keep, drop = FALSE] %*%
                       diag(1.0 / sqrt(eig_m$values[keep]), nrow = length(keep)))
      h <- rowSums(Q^2)
      d_full <- as.vector(Q %*% colSums(Q))
      max_diag_err <- max(abs(1.0 - h))
      if (max_diag_err > 1e-2 && c_n <= 4000L) {
        D_cc <- as.matrix(stats::dist(cell_trajectory))
        W_dense <- exp(-0.5 * (D_cc / car_bw)^2)
        if (car_zero_diag) diag(W_dense) <- 0.0
        lr <- list(exact_dense = TRUE, W = W_dense, d_vec = rowSums(W_dense), max_diag_err = 0.0)
      } else {
        lr <- list(
          exact_dense = FALSE, Q = Q,
          d_base = if (car_zero_diag) (d_full - h) else d_full,
          diag_shift = if (car_zero_diag) h else rep(0.0, c_n),
          max_diag_err = max_diag_err
        )
      }
    } else {
      lr <- build_kernel_lowrank(as.numeric(cell_trajectory), ell = car_bw, zero_diag = car_zero_diag)
    }

    n_car_added <- 0L
    for (ph in phi_valid) {
      Ac <- compute_A_car_woodbury(Z_w, lr, phi = ph, cell_scale = c_scale)
      if (!is.null(Ac)) {
        A_list[[length(A_list) + 1L]] <- Ac
        cand_labels <- c(cand_labels, paste0("car_", formatC(ph, format = "fg")))
        cand_families <- c(cand_families, "car")
        cand_phi_vals <- c(cand_phi_vals, ph)
        n_car_added <- n_car_added + 1L
      }
    }
    if (n_car_added == 0L) {
      warning("All CAR candidates were degenerate at the supplied car_bw/phi; falling back to independent-cell LMM.")
    }
  } else if (isTRUE(CAR) && is.null(cell_trajectory)) {
    warning("CAR = TRUE requires cell trajectory or coordinates; falling back to independent-cell LMM.")
  }

  # Pre-eigendecompose each G x G candidate ONCE across all N bulk samples
  n_cand <- length(A_list)
  precomp <- lapply(seq_len(n_cand), function(k) {
    eig <- eigen(A_list[[k]], symmetric = TRUE)
    U <- eig$vectors
    lam <- pmax(eig$values, 0.0)
    Y_t <- crossprod(U, Y_w)
    X_t <- crossprod(U, X_w)
    E_t <- crossprod(U, E_w)
    fit <- spectral_reml_batch_cpp(Y_t, X_t, lam)
    list(lam = lam, Y_t = Y_t, X_t = X_t, E_t = E_t, fit = fit)
  })

  # Select maximum-logL valid candidate per bulk sample
  logL_mat <- sapply(precomp, function(pc) {
    ll <- as.numeric(pc$fit$logL)
    ll[!pc$fit$ok] <- -Inf
    ll
  })
  if (is.null(dim(logL_mat))) logL_mat <- matrix(logL_mat, nrow = N, ncol = n_cand)

  fit_ok <- apply(logL_mat, 1, function(r) any(is.finite(r)))
  best_k <- rep(NA_integer_, N)
  if (any(fit_ok)) {
    best_k[fit_ok] <- max.col(logL_mat[fit_ok, , drop = FALSE], ties.method = "first")
  }

  beta_mat  <- matrix(NA_real_, nrow = M, ncol = N, dimnames = list(colnames(ExpBin), colnames(bulk)))
  se_mat    <- matrix(NA_real_, nrow = M, ncol = N, dimnames = list(colnames(ExpBin), colnames(bulk)))
  ident_mat <- matrix(FALSE, nrow = M, ncol = N, dimnames = list(colnames(ExpBin), colnames(bulk)))
  sg2_vec   <- se2_vec <- logL_vec <- rep(NA_real_, N)
  sel_lbl   <- sel_fam <- rep(NA_character_, N)
  sel_phi   <- rep(NA_real_, N)

  for (k in unique(best_k[!is.na(best_k)])) {
    idx <- which(best_k == k)
    pc <- precomp[[k]]
    gls <- spectral_gls_batch_cpp(
      pc$Y_t[, idx, drop = FALSE],
      pc$X_t,
      pc$E_t,
      pc$fit$sg2[idx],
      pc$fit$se2[idx],
      pc$lam
    )
    beta_mat[, idx]  <- gls$beta
    se_mat[, idx]    <- gls$se
    ident_mat[, idx] <- gls$identifiable
    sg2_vec[idx]     <- pc$fit$sg2[idx]
    se2_vec[idx]     <- pc$fit$se2[idx]
    logL_vec[idx]    <- pc$fit$logL[idx]
    sel_lbl[idx]     <- cand_labels[k]
    sel_fam[idx]     <- cand_families[k]
    sel_phi[idx]     <- cand_phi_vals[k]
  }

  list(
    abundance = beta_mat,
    se = se_mat,
    model_info = list(
      model = "lmm_gls",
      CAR = CAR,
      phi_grid = phi,
      car_bw = car_bw,
      car_zero_diag = car_zero_diag,
      geneWeight = geneWeight,
      densityBalance = densityBalance,
      selected_candidate = stats::setNames(sel_lbl, colnames(bulk)),
      selected_cov_family = stats::setNames(sel_fam, colnames(bulk)),
      selected_phi = stats::setNames(sel_phi, colnames(bulk)),
      sg2 = stats::setNames(sg2_vec, colnames(bulk)),
      se2 = stats::setNames(se2_vec, colnames(bulk)),
      logL = stats::setNames(logL_vec, colnames(bulk)),
      fit_ok = stats::setNames(fit_ok, colnames(bulk)),
      identifiable = ident_mat,
      gene_weights = stats::setNames(w_g, rownames(bulk))
    )
  )
}

#' Core Engine 2 & 3: Two-Component GP-BLUP & REML-Calibrated Non-Negative GP-MAP+
#' Uses rank-revealing X projection, shared PSD effective prior K_eff across REML/BLUP/MAP,
#' exact zero-signal boundary handling, and positive-gain deshrinkage.
#' @keywords internal
Decov_gp <- function(bulk, ExpCell, ExpBin, covariates, cell_state, state_names, D_bin,
                     mode = c("gp_blup", "gp_map"),
                     kernel = c("exp", "matern32", "rbf", "diffusion"),
                     deshrink = FALSE,
                     ell_grid = c(0.06, 0.12, 0.22, 0.40),
                     alpha_het_grid = c(0.0, 0.05, 0.25, 1.0, 4.0),
                     geneWeight = "sqrt",
                     densityBalance = "none") {
  mode <- match.arg(mode)
  kernel <- match.arg(kernel)
  if (length(ell_grid) == 0L || any(!is.finite(ell_grid)) || any(ell_grid <= 0.0)) {
    stop("'ell_grid' must be a non-empty vector of strictly positive numbers.")
  }
  if (length(alpha_het_grid) == 0L || any(!is.finite(alpha_het_grid)) || any(alpha_het_grid < 0.0)) {
    stop("'alpha_het_grid' must be a non-empty vector of non-negative numbers.")
  }

  bulk <- as.matrix(bulk)
  ExpCell <- as.matrix(ExpCell)
  ExpBin <- as.matrix(ExpBin)
  covariates <- reduce_full_rank_X(as.matrix(covariates))

  w_g <- compute_gene_weights(ExpBin, geneWeight)
  Y_w <- bulk * w_g
  Z_w <- ExpCell * w_g
  E_w <- ExpBin * w_g
  X_w <- reduce_full_rank_X(covariates * w_g)

  M <- ncol(E_w)
  N <- ncol(Y_w)
  c_n <- ncol(Z_w)

  # Orthogonal decomposition: within-state individual-cell residual matrix Z_perp
  b_map <- match(cell_state, state_names)
  Z_perp <- Z_w - E_w[, b_map, drop = FALSE]
  c_scale <- compute_cell_density_scale(cell_state, densityBalance)
  Z_perp_use <- if (!is.null(c_scale)) sweep(Z_perp, 2, c_scale, "*") else Z_perp
  A_het <- tcrossprod(Z_perp_use) / c_n
  tr_het_raw <- mean(diag(A_het))
  expr_energy <- mean(rowSums(E_w^2)) / max(M, 1L)
  has_het <- is.finite(tr_het_raw) && (tr_het_raw > 1e-12 * max(expr_energy, .Machine$double.xmin))
  tr_het <- if (has_het) tr_het_raw else 1.0
  A_het_n <- if (has_het) (A_het / tr_het) else matrix(0.0, nrow(A_het), ncol(A_het))

  # If A_het == 0 (e.g. 1 cell per state), collapse alpha_het_grid to 0 to avoid redundant ties
  ah_use_grid <- if (has_het) unique(alpha_het_grid) else c(0.0)

  # Precompute candidate (ell, alpha_het) eigendecompositions once across all N bulks
  # using identical K_eff across REML, BLUP, and MAP
  cands <- list()
  any_projected <- FALSE
  for (el in ell_grid) {
    K_raw <- make_kernel_matrix(D_bin, ell = el, kernel = kernel)
    if (isTRUE(attr(K_raw, "projected"))) any_projected <- TRUE
    eig_K <- eigen(K_raw, symmetric = TRUE)
    dK <- pmax(eig_K$values, 0.0)
    # If gp_map needs K_eff^-1 and K_raw is numerically singular, apply tiny shared jitter
    # to K_eff before building A_sig so REML, BLUP, and MAP share one exact prior
    if (mode == "gp_map" && min(dK) <= 1e-8 * max(dK, 1.0)) {
      eps_k <- 1e-6
      K_eff <- (1.0 - eps_k) * K_raw + eps_k * diag(M)
      K_eff <- 0.5 * (K_eff + t(K_eff))
      eig_K <- eigen(K_eff, symmetric = TRUE)
      dK <- pmax(eig_K$values, 1e-12)
    } else {
      K_eff <- K_raw
    }

    L_pen <- NULL
    if (mode == "gp_map") {
      # Exact square-root inverse of K_eff: L_pen^T L_pen = K_eff^-1
      L_pen <- (1.0 / sqrt(dK)) * t(eig_K$vectors)
    }

    A_sig <- (E_w %*% K_eff %*% t(E_w)) / M
    tr_sig_raw <- mean(diag(A_sig))
    tr_sig <- if (is.finite(tr_sig_raw) && tr_sig_raw > 0.0) tr_sig_raw else 1.0
    A_sig_n <- A_sig / tr_sig

    for (ah in ah_use_grid) {
      Ac <- A_sig_n + ah * A_het_n
      Ac <- 0.5 * (Ac + t(Ac))
      eig <- eigen(Ac, symmetric = TRUE)
      U <- eig$vectors
      lam <- pmax(eig$values, 0.0)
      Y_t <- crossprod(U, Y_w)
      X_t <- crossprod(U, X_w)
      E_t <- crossprod(U, E_w)
      fit <- spectral_reml_batch_cpp(Y_t, X_t, lam)
      cands[[length(cands) + 1L]] <- list(
        ell = el, ah = ah, K = K_eff, L_pen = L_pen, tr_sig = tr_sig,
        lam = lam, Y_t = Y_t, X_t = X_t, E_t = E_t, fit = fit
      )
    }
  }

  # Select optimal valid (ell, alpha_het) per bulk sample
  n_cand <- length(cands)
  logL_mat <- sapply(cands, function(cd) {
    ll <- as.numeric(cd$fit$logL)
    ll[!cd$fit$ok] <- -Inf
    ll
  })
  if (is.null(dim(logL_mat))) logL_mat <- matrix(logL_mat, nrow = N, ncol = n_cand)

  fit_ok <- apply(logL_mat, 1, function(r) any(is.finite(r)))
  best_k <- rep(NA_integer_, N)
  if (any(fit_ok)) {
    best_k[fit_ok] <- max.col(logL_mat[fit_ok, , drop = FALSE], ties.method = "first")
  }

  ab_mat      <- matrix(NA_real_, nrow = M, ncol = N, dimnames = list(state_names, colnames(bulk)))
  se_mat      <- matrix(NA_real_, nrow = M, ncol = N, dimnames = list(state_names, colnames(bulk)))
  score_mat   <- matrix(NA_real_, nrow = M, ncol = N, dimnames = list(state_names, colnames(bulk)))
  desh_ok_mat <- matrix(FALSE, nrow = M, ncol = N, dimnames = list(state_names, colnames(bulk)))
  sel_ell <- sel_ah <- sg2_vec <- se2_vec <- logL_vec <- tr_sig_vec <- rep(NA_real_, N)
  zero_sig_vec <- rep(FALSE, N)

  # Pre-eigendecompose A_het_n ONCE if gp_map is requested
  if (mode == "gp_map") {
    eig_h <- eigen(0.5 * (A_het_n + t(A_het_n)), symmetric = TRUE)
    U_h <- eig_h$vectors
    lam_h <- pmax(eig_h$values, 0.0)
    Xh_t <- crossprod(U_h, X_w)
    Yh_t <- crossprod(U_h, Y_w)
    Eh_t <- crossprod(U_h, E_w)
  }

  for (k in unique(best_k[!is.na(best_k)])) {
    idx <- which(best_k == k)
    cd <- cands[[k]]
    sg2_sub <- cd$fit$sg2[idx]
    se2_sub <- cd$fit$se2[idx]
    c_w_sub <- sg2_sub / (M * cd$tr_sig)

    # Exact Bayesian posterior mean, SD, and score direction in C++
    gp_out <- spectral_gp_blup_batch_cpp(
      cd$Y_t[, idx, drop = FALSE],
      cd$X_t,
      cd$E_t,
      cd$K,
      sg2_sub,
      se2_sub,
      cd$lam,
      c_w_sub
    )
    se_mat[, idx]       <- gp_out$post_se
    score_mat[, idx]    <- gp_out$score_dir
    desh_ok_mat[, idx]  <- gp_out$deshrink_ok
    zero_sig_vec[idx]   <- gp_out$zero_signal
    sel_ell[idx]        <- cd$ell
    sel_ah[idx]         <- cd$ah
    tr_sig_vec[idx]     <- cd$tr_sig
    sg2_vec[idx]        <- sg2_sub
    se2_vec[idx]        <- se2_sub
    logL_vec[idx]       <- cd$fit$logL[idx]

    if (mode == "gp_blup") {
      ab_mat[, idx] <- if (isTRUE(deshrink)) gp_out$w_deshrunk else gp_out$w_blup
    } else {
      # Exact REML-Calibrated Non-Negative GP-MAP+ (Henderson constrained mode)
      for (ii in seq_along(idx)) {
        j <- idx[ii]
        # Exact zero at zero fitted signal variance c_w == 0
        if (!is.finite(c_w_sub[ii]) || c_w_sub[ii] <= 0.0) {
          ab_mat[, j] <- 0.0
          next
        }
        su2_n <- sg2_sub[ii] * cd$ah
        d_R <- su2_n * lam_h + se2_sub[ii]
        d_R_max <- max(d_R)
        if (!is.finite(d_R_max)) {
          ab_mat[, j] <- NA_real_
          next
        }
        if (d_R_max <= 0.0) {
          # Pure noiseless boundary (se2 == 0, alpha_het == 0): tightly enforce Q_perp^T (E w - y) = 0
          # while minimizing w^T C^{-1} w subject to w >= 0
          sig_scale <- max(sg2_sub[ii] * cd$tr_sig, .Machine$double.xmin)
          r_floor <- 1e-10 * sig_scale
        } else {
          r_floor <- 1e-10 * d_R_max
        }
        inv_sd_h <- 1.0 / sqrt(pmax(d_R, r_floor))
        yw <- Yh_t[, j] * inv_sd_h
        Xw <- Xh_t * inv_sd_h
        Ew <- Eh_t * inv_sd_h
        # Slice orthonormal Qx to numerical rank
        qrX <- qr(Xw, tol = 1e-10)
        rX <- qrX$rank
        if (rX > 0L) {
          Qx <- qr.Q(qrX)[, seq_len(rX), drop = FALSE]
          yw_p <- yw - as.vector(Qx %*% crossprod(Qx, yw))
          Ew_p <- Ew - Qx %*% crossprod(Qx, Ew)
        } else {
          yw_p <- yw
          Ew_p <- Ew
        }
        lam_pen <- sqrt(1.0 / c_w_sub[ii])
        fit_nn <- nnls::nnls(rbind(Ew_p, lam_pen * cd$L_pen), c(yw_p, rep(0.0, M)))
        ab_mat[, j] <- if (identical(fit_nn$mode, 1L)) fit_nn$x else NA_real_
      }
    }
  }

  list(
    abundance = ab_mat,
    se = se_mat,
    model_info = list(
      model = mode,
      kernel = kernel,
      deshrink = deshrink,
      ell_grid = ell_grid,
      alpha_het_grid = ah_use_grid,
      geneWeight = geneWeight,
      densityBalance = densityBalance,
      selected_ell = stats::setNames(sel_ell, colnames(bulk)),
      selected_alpha_het = stats::setNames(sel_ah, colnames(bulk)),
      tr_sig = stats::setNames(tr_sig_vec, colnames(bulk)),
      tr_het = tr_het_raw,
      has_het = has_het,
      sg2 = stats::setNames(sg2_vec, colnames(bulk)),
      se2 = stats::setNames(se2_vec, colnames(bulk)),
      logL = stats::setNames(logL_vec, colnames(bulk)),
      fit_ok = stats::setNames(fit_ok, colnames(bulk)),
      zero_signal = stats::setNames(zero_sig_vec, colnames(bulk)),
      score_dir = score_mat,
      deshrink_ok = desh_ok_mat,
      kernel_projected = any_projected,
      gene_weights = stats::setNames(w_g, rownames(bulk))
    )
  )
}

#' Legacy Deconvolution Engine Wrapper
#'
#' Retained for backwards compatibility with MeDuSA v1.0; dispatches to the
#' Spectral 1D REML + FWL-GLS engine and returns the abundance matrix.
#'
#' @param ncpu Legacy integer parameter retained for API compatibility.
#' @param bulk Numeric bulk expression matrix (genes x samples).
#' @param ExpCell Numeric focal single-cell expression matrix (genes x cells).
#' @param ExpBin Numeric cell-state mean expression matrix (genes x states).
#' @param start Legacy parameter retained for API compatibility.
#' @param covariates Numeric fixed-effect design matrix (genes x covariates).
#' @param maxiter Legacy parameter retained for API compatibility.
#' @param phi Numeric vector of CAR autocorrelation parameters.
#' @param CAR Logical; enable CAR cell-cell covariance.
#' @param cell_trajectory Numeric vector or matrix of focal cell coordinates.
#' @param geneWeight Gene weighting scheme (\code{"none"}, \code{"sqrt"}, \code{"mean"}, \code{"sd"}).
#' @param densityBalance Cell density balancing scheme (\code{"none"}, \code{"sqrt"}, \code{"inverse"}).
#' @param cell_state Optional character vector of focal cell state assignments.
#' @return A numeric matrix of estimated cell-state abundances (states x samples).
#' @export
Decov <- function(ncpu = 1, bulk, ExpCell, ExpBin, start = c(1e-3, 1e-3), covariates,
                  maxiter = 1e4, phi = seq(0.1, 0.9, by = 0.1), CAR = FALSE,
                  cell_trajectory, geneWeight = "none", densityBalance = "none",
                  cell_state = NULL) {
  out <- Decov_lmm_gls(
    bulk = bulk, ExpCell = ExpCell, ExpBin = ExpBin, covariates = covariates,
    cell_trajectory = cell_trajectory, cell_state = cell_state,
    CAR = CAR, phi = phi, geneWeight = geneWeight, densityBalance = densityBalance
  )
  out$abundance
}
