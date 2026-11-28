test_that("Constrained GP-MAP satisfies exact KKT optimality with non-constant X", {
  set.seed(2026)
  G <- 45; M <- 8; c_n <- 80
  X <- cbind(1, rnorm(G))
  E <- matrix(abs(rnorm(G * M, 3, 1)), G, M, dimnames = list(paste0("G", 1:G), paste0("S", 1:M)))
  D <- as.matrix(stats::dist(seq(0, 1, length.out = M)))
  K <- exp(-D / 0.25)
  Z_perp <- matrix(rnorm(G * c_n, 0, 0.5), G, c_n)
  w_true <- c(0, 0, 0.2, 0.5, 0.3, 0, 0, 0)
  y <- as.vector(X %*% c(1.5, -0.8) + E %*% w_true + rnorm(G, 0, 0.3))
  A_het <- tcrossprod(Z_perp) / c_n

  cell_st <- rep(colnames(E), each = c_n / M)
  Z_full <- E[, match(cell_st, colnames(E))] + Z_perp
  rownames(Z_full) <- rownames(E); colnames(Z_full) <- paste0("C", 1:c_n)
  y_mat <- matrix(y, G, 1, dimnames = list(rownames(E), "S1"))

  res_map <- MeDuSA:::Decov_gp(
    bulk = y_mat, ExpCell = Z_full, ExpBin = E, covariates = X,
    cell_state = cell_st, state_names = colnames(E), D_bin = D,
    mode = "gp_map", kernel = "exp", ell_grid = c(0.25), alpha_het_grid = c(0.3),
    geneWeight = "none"
  )
  w_hat <- as.vector(res_map$abundance[, 1])
  expect_true(all(w_hat >= 0))

  # Verify KKT gradient of 0.5 * (y - X beta - E w)^T R^-1 (y - X beta - E w) + 0.5 * w^T C^-1 w
  sg2_m <- res_map$model_info$sg2[1]; se2_m <- res_map$model_info$se2[1]
  c_w_m <- sg2_m / (M * res_map$model_info$tr_sig[1])
  R_m <- se2_m * diag(G) + sg2_m * 0.3 * (A_het / res_map$model_info$tr_het)
  Ri <- solve(R_m)
  P_R <- Ri - Ri %*% X %*% solve(t(X) %*% Ri %*% X) %*% t(X) %*% Ri
  grad <- as.vector(t(E) %*% P_R %*% (E %*% w_hat - y) + solve(c_w_m * K) %*% w_hat)
  expect_true(all(grad >= -1e-7 * max(abs(grad), 1)))
  expect_lt(max(abs(w_hat * grad)), 1e-7 * max(abs(grad), 1))
})

test_that("Indefinite 4-cycle kernel detection, PSD diffusion kernel, and narrow-bw Woodbury CAR oracle", {
  # 4-cycle shortest-path metric with rbf ell=1 has min eig = -0.158463
  D_c4 <- matrix(c(0, 0.5, 1, 0.5,
                   0.5, 0, 0.5, 1,
                   1, 0.5, 0, 0.5,
                   0.5, 1, 0.5, 0), 4, 4)
  expect_warning(K_proj <- MeDuSA:::make_kernel_matrix(D_c4, ell = 1.0, kernel = "rbf"), "indefinite")
  expect_true(isTRUE(attr(K_proj, "projected")))
  expect_gte(min(eigen(K_proj, symmetric = TRUE)$values), -1e-10)

  # Guaranteed PSD diffusion kernel emits zero warnings
  expect_silent(K_diff <- MeDuSA:::make_kernel_matrix(D_c4, ell = 1.0, kernel = "diffusion"))
  expect_gte(min(eigen(K_diff, symmetric = TRUE)$values), -1e-10)

  # Narrow car_bw = 0.002 with zero_diag = TRUE matches exact dense CAR to machine precision
  set.seed(11)
  t_vec <- seq(0, 1, length.out = 121)
  Z <- matrix(rnorm(30 * 121), 30, 121)
  lr <- MeDuSA:::build_kernel_lowrank(t_vec, ell = 0.002, zero_diag = TRUE)
  A_fast <- MeDuSA:::compute_A_car_woodbury(Z, lr, phi = 0.5)
  W_dense <- exp(-0.5 * (outer(t_vec, t_vec, "-") / 0.002)^2)
  diag(W_dense) <- 0
  Prec_dense <- diag(rowSums(W_dense)) - 0.5 * W_dense
  A_dense <- (Z %*% solve(Prec_dense) %*% t(Z)) / 121
  expect_lt(max(abs(A_fast - A_dense)) / max(abs(A_dense)), 1e-10)
})

test_that("Exact LOESS smoother matrix, single-sample bulk, SE provenance, CAR/LMM, 2D spatial, and stateCol-only", {
  set.seed(42)
  G <- 80; c_n <- 160
  pt <- seq(0, 1, length.out = c_n)
  peaks <- seq(0, 1, length.out = G)
  mu <- exp(-((outer(peaks, pt, "-"))^2) / (2 * 0.14^2)) * 25
  cnt <- matrix(rpois(G * c_n, lambda = as.vector(mu) + 0.5), nrow = G, ncol = c_n,
                dimnames = list(paste0("Gene", seq_len(G)), paste0("Cell", seq_len(c_n))))
  sce <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt, sparse = TRUE))
  ))
  sce$cell_type <- "focal"
  sce$cell_trajectory <- pt

  # 1. Exact LOESS smoother matrix equivalence
  tb_test <- seq(0, 1, length.out = 25)
  Y_sm <- matrix(rnorm(25 * 30), 25, 30)
  S_mat <- MeDuSA:::build_loess_smoother_matrix(tb_test, span = 0.35)
  expect_lt(max(abs(S_mat %*% Y_sm - apply(Y_sm, 2, function(y) stats::predict(stats::loess(y ~ tb_test, span = 0.35))))), 1e-12)

  # 2. Single-sample bulk + raw_se vs fractional SE provenance across models
  w_true <- exp(-((pt - 0.6)^2) / (2 * 0.12^2)); w_true <- w_true / sum(w_true)
  bulk1 <- matrix(as.vector(cnt %*% w_true) + rnorm(G, 0, 0.2), nrow = G, ncol = 1,
                  dimnames = list(rownames(cnt), "S1"))

  obj_raw <- MeDuSA::MeDuSA(bulk1, sce, select.ct = "focal", markerGene = rownames(cnt),
                            resolution = 20, model = "gp_blup", fractional = FALSE, verbose = FALSE)
  expect_true(all(is.finite(obj_raw@Estimation$cell_state_se) & obj_raw@Estimation$cell_state_se >= 0))

  obj_frac <- MeDuSA::MeDuSA(bulk1, sce, select.ct = "focal", markerGene = rownames(cnt),
                             resolution = 20, model = "gp_blup", fractional = TRUE, verbose = FALSE)
  expect_true(all(is.na(obj_frac@Estimation$cell_state_se)))
  expect_true(all(is.finite(obj_frac@Estimation$raw_se) & obj_frac@Estimation$raw_se >= 0))
  expect_equal(sum(obj_frac@Estimation$cell_state_abundance[, 1]), 1.0, tolerance = 1e-10)
  # Peak abundance should be near pt = 0.6 (states 11..15 out of 20)
  peak_idx <- which.max(obj_frac@Estimation$cell_state_abundance[, 1])
  expect_true(peak_idx >= 10L && peak_idx <= 16L)

  # GP-MAP+, CAR, and LMM modes all succeed cleanly
  obj_map <- MeDuSA::MeDuSA(bulk1, sce, select.ct = "focal", markerGene = rownames(cnt),
                            resolution = 20, model = "gp_map", fractional = TRUE, verbose = FALSE)
  expect_equal(sum(obj_map@Estimation$cell_state_abundance[, 1]), 1.0, tolerance = 1e-10)

  obj_car <- MeDuSA::MeDuSA(bulk1, sce, select.ct = "focal", markerGene = rownames(cnt),
                            resolution = 20, model = "lmm_gls", CAR = TRUE, fractional = TRUE, verbose = FALSE)
  expect_equal(sum(obj_car@Estimation$cell_state_abundance[, 1]), 1.0, tolerance = 1e-10)

  obj_lmm <- MeDuSA::MeDuSA(bulk1, sce, select.ct = "focal", markerGene = rownames(cnt),
                            resolution = 20, model = "lmm_gls", CAR = FALSE, fractional = TRUE, verbose = FALSE)
  expect_equal(sum(obj_lmm@Estimation$cell_state_abundance[, 1]), 1.0, tolerance = 1e-10)

  # 3. 2D spatial coords + stateCol-only mode (no cell_trajectory column!)
  coords2d <- cbind(x = pt, y = sin(pi * pt))
  rownames(coords2d) <- colnames(sce)
  obj_2d <- MeDuSA::MeDuSA(bulk1, sce, select.ct = "focal", markerGene = rownames(cnt),
                           resolution = 10, coords = coords2d, model = "gp_map", fractional = TRUE, verbose = FALSE)
  expect_equal(ncol(obj_2d@Estimation$StateCoords), 2L)
  expect_equal(sum(obj_2d@Estimation$cell_state_abundance[, 1]), 1.0, tolerance = 1e-10)

  sce_st <- sce
  sce_st@meta.data$cell_trajectory <- NULL
  sce_st$my_state <- paste0("St", rep(1:4, each = c_n / 4))
  obj_st <- MeDuSA::MeDuSA(bulk1, sce_st, select.ct = "focal", markerGene = rownames(cnt),
                           stateCol = "my_state", model = "gp_map", fractional = TRUE, verbose = FALSE)
  expect_equal(nrow(obj_st@Estimation$cell_state_abundance), 4L)
  expect_equal(sum(obj_st@Estimation$cell_state_abundance[, 1]), 1.0, tolerance = 1e-10)
})

test_that("GP-MAP se2=0 boundary, raw_se provenance, Woodbury exact_dense=FALSE, scale invariance, and post-processing", {
  # 1. Feasible noiseless boundary fit (se2 == 0, alpha_het == 0) recovers w = (0,0,0,0,1)
  E5 <- diag(c(1, 1, 1, 1, 4))
  rownames(E5) <- paste0("G", 1:5); colnames(E5) <- paste0("S", 1:5)
  y5 <- matrix(E5[, 5], ncol = 1, dimnames = list(rownames(E5), "B1"))
  D5 <- matrix(1, 5, 5, dimnames = list(colnames(E5), colnames(E5))); diag(D5) <- 0
  res_bdy <- MeDuSA:::Decov_gp(
    bulk = y5, ExpCell = E5, ExpBin = E5, covariates = matrix(1, 5, 1),
    cell_state = colnames(E5), state_names = colnames(E5), D_bin = D5,
    mode = "gp_map", kernel = "exp", ell_grid = 0.06, alpha_het_grid = 0.0, geneWeight = "none"
  )
  expect_true(all(is.finite(res_bdy$abundance[, 1])))
  expect_equal(as.numeric(res_bdy$abundance[, 1]), c(0, 0, 0, 0, 1), tolerance = 1e-4)

  # 2. Coincident states in diffusion kernel + slightly negative RBF eigenvalue clipped cleanly
  D0 <- matrix(0, 3, 3)
  expect_silent(K0 <- MeDuSA:::make_kernel_matrix(D0, ell = 0.5, kernel = "diffusion"))
  expect_equal(as.numeric(K0), rep(1.0, 9))

  D_c4 <- matrix(c(0, 0.5, 1, 0.5, 0.5, 0, 0.5, 1, 1, 0.5, 0, 0.5, 0.5, 1, 0.5, 0), 4, 4)
  K_tiny_neg <- MeDuSA:::make_kernel_matrix(D_c4, ell = 0.45290979991769365, kernel = "rbf")
  expect_gte(min(eigen(K_tiny_neg, symmetric = TRUE)$values), -1e-12)

  # 3. Woodbury path (exact_dense == FALSE) matches dense CAR to high precision
  set.seed(12)
  t_vec <- seq(0, 1, length.out = 121)
  Z <- matrix(rnorm(25 * 121), 25, 121)
  lr_w <- MeDuSA:::build_kernel_lowrank(t_vec, ell = 0.15, zero_diag = FALSE)
  expect_false(isTRUE(lr_w$exact_dense))
  A_wb <- MeDuSA:::compute_A_car_woodbury(Z, lr_w, phi = 0.5)
  W_d <- exp(-0.5 * (outer(t_vec, t_vec, "-") / 0.15)^2)
  A_d <- (Z %*% solve(diag(rowSums(W_d)) - 0.5 * W_d) %*% t(Z)) / 121
  expect_lt(max(abs(A_wb - A_d)) / max(abs(A_d)), 1e-6)

  # 4. Tiny-scale covariate 1e-13 * (1:5) is retained by equilibrated QR
  X_tiny <- cbind(1, 1e-13 * (1:5))
  expect_equal(ncol(MeDuSA:::reduce_full_rank_X(X_tiny)), 2L)

  # 5. Identity smoother preserves finite entries beside NA; truncate handles c(-1e13, 1) -> c(0, 1)
  ab_na <- matrix(c(NA_real_, 2, 3), ncol = 1, dimnames = list(c("S1", "S2", "S3"), "B1"))
  sm_id <- MeDuSA:::smooth_abundance(ab_na, smoother_mat = diag(3))
  expect_true(is.na(sm_id[1, 1]))
  expect_equal(as.numeric(sm_id[2:3, 1]), c(2, 3))

  ab_tr <- matrix(c(-1e13, 1), ncol = 1, dimnames = list(c("S1", "S2"), "B1"))
  nrm <- MeDuSA:::normalize_abundance(ab_tr, method = "truncate", zeroPolicy = "na")
  expect_equal(as.numeric(nrm[, 1]), c(0, 1), tolerance = 1e-12)

  # 6. raw_se is NA for gp_map and deshrunk gp_blup (not Gaussian BLUP SD)
  set.seed(5)
  G <- 30; c_n <- 60; pt <- seq(0, 1, length.out = c_n)
  cnt <- matrix(rpois(G * c_n, lambda = 5 + 15 * outer(seq(0, 1, length.out = G), pt)), G, c_n,
                dimnames = list(paste0("G", 1:G), paste0("C", 1:c_n)))
  sce <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt, sparse = TRUE))
  ))
  sce$cell_type <- "focal"; sce$cell_trajectory <- pt
  b1 <- matrix(rowMeans(cnt), G, 1, dimnames = list(rownames(cnt), "S1"))
  om <- MeDuSA::MeDuSA(b1, sce, select.ct = "focal", markerGene = rownames(cnt),
                       resolution = 6, model = "gp_map", verbose = FALSE)
  expect_true(all(is.na(om@Estimation$raw_se)))
  expect_true(all(is.na(om@Estimation$cell_state_se)))
})

test_that("Intercept-invariant GP-MAP boundary, shift_neg scaling, and 2D dense CAR fallback", {
  # Intercept-shifted noiseless GP-MAP boundary still recovers w = (0,0,0,0,1)
  E5 <- diag(c(1, 1, 1, 1, 4))
  rownames(E5) <- paste0("G", 1:5); colnames(E5) <- paste0("S", 1:5)
  y5_shift <- matrix(E5[, 5] + 1e6, ncol = 1, dimnames = list(rownames(E5), "B1"))
  D5 <- matrix(1, 5, 5, dimnames = list(colnames(E5), colnames(E5))); diag(D5) <- 0
  res_sh <- MeDuSA:::Decov_gp(
    bulk = y5_shift, ExpCell = E5, ExpBin = E5, covariates = matrix(1, 5, 1),
    cell_state = colnames(E5), state_names = colnames(E5), D_bin = D5,
    mode = "gp_map", kernel = "exp", ell_grid = 0.06, alpha_het_grid = 0.0, geneWeight = "none"
  )
  expect_equal(as.numeric(res_sh$abundance[, 1]), c(0, 0, 0, 0, 1), tolerance = 1e-4)

  # shift_neg handles c(-1e13, -1e13 + 1) -> c(0, 1)
  ab_sh <- matrix(c(-1e13, -1e13 + 1), ncol = 1, dimnames = list(c("S1", "S2"), "B1"))
  expect_equal(as.numeric(MeDuSA:::normalize_abundance(ab_sh, method = "shift_neg")[, 1]),
               c(0, 1), tolerance = 1e-12)

  # 2D narrow-bw CAR dense fallback (>60 coords) executes cleanly without crashing on d_vec
  set.seed(19)
  c2d <- matrix(runif(80 * 2), 80, 2)
  Z2d <- matrix(abs(rnorm(20 * 80, 3, 1)), 20, 80, dimnames = list(paste0("G", 1:20), paste0("C", 1:80)))
  E2d <- Z2d[, 1:4]; colnames(E2d) <- paste0("S", 1:4)
  b2d <- matrix(rowMeans(Z2d), 20, 1, dimnames = list(rownames(Z2d), "B1"))
  fit_2d_car <- MeDuSA:::Decov_lmm_gls(
    bulk = b2d, ExpCell = Z2d, ExpBin = E2d, covariates = matrix(1, 20, 1),
    phi = c(0.5), CAR = TRUE, cell_trajectory = c2d, car_bw = 0.02, geneWeight = "none"
  )
  expect_true(all(is.finite(fit_2d_car$abundance[, 1])))
})
