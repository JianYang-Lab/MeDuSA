test_that("MeDuSA_VarExplain computes calibrated RLRT, unit-invariance, single-cell rank-1, and n_rlrt_sim = 0", {
  set.seed(42)
  G <- 80; c_n <- 160
  pt <- seq(0, 1, length.out = c_n)
  peaks <- seq(0, 1, length.out = G)
  mu <- exp(-((outer(peaks, pt, "-"))^2) / (2 * 0.14^2)) * 25
  cnt <- matrix(rpois(G * c_n, lambda = as.vector(mu) + 0.5), nrow = G, ncol = c_n,
                dimnames = list(paste0("Gene", seq_len(G)), paste0("Cell", seq_len(c_n))))
  cnt[, 1:5] <- 0 # all-zero cells must not produce NaN after cell standardization

  sce <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt, sparse = TRUE))
  ))
  sce$cell_type <- "focal"
  sce$cell_trajectory <- pt

  w1 <- exp(-((pt - 0.3)^2) / (2 * 0.12^2)); w1 <- w1 / sum(w1)
  w2 <- exp(-((pt - 0.7)^2) / (2 * 0.12^2)); w2 <- w2 / sum(w2)
  bulk <- cbind(
    Sig1  = as.vector(cnt %*% w1) + rnorm(G, 0, 0.2),
    Sig2  = as.vector(cnt %*% w2) + rnorm(G, 0, 0.2),
    Noise = rnorm(G, 10, 5)
  )
  rownames(bulk) <- rownames(cnt)

  obj <- MeDuSA::MeDuSA(bulk, sce, select.ct = "focal", markerGene = rownames(cnt),
                        resolution = 15, model = "gp_blup", fractional = TRUE, verbose = FALSE)
  obj <- MeDuSA::MeDuSA_VarExplain(obj, n_rlrt_sim = 500L, seed = 42L)

  ve <- obj@VarianceExplain
  expect_true(all(is.finite(ve$VarExplain) & ve$VarExplain >= 0 & ve$VarExplain <= 1))
  expect_true(all(is.finite(ve$Pval_LRT) & ve$Pval_LRT > 0 & ve$Pval_LRT <= 1))
  expect_lt(ve$Pval_LRT["Sig1"], 0.01)
  expect_lt(ve$Pval_LRT["Sig2"], 0.01)
  expect_gt(ve$VarExplain["Sig1"], 0.5)
  expect_gt(ve$Pval_LRT["Noise"], 0.05)

  # Unit invariance under 1e-14 scaling of expression units
  obj_scaled <- obj
  obj_scaled@ExpProfile_bulk <- obj@ExpProfile_bulk * 1e-14
  obj_scaled@ExpProfile_cell <- obj@ExpProfile_cell * 1e-14
  obj_scaled <- MeDuSA::MeDuSA_VarExplain(obj_scaled, n_rlrt_sim = 500L, seed = 42L)
  expect_equal(obj_scaled@VarianceExplain$VarExplain, ve$VarExplain, tolerance = 1e-8)
  expect_equal(obj_scaled@VarianceExplain$Pval_RLRT, ve$Pval_RLRT, tolerance = 1e-8)

  # Single non-constant reference cell with large baseline offset (1e13 + x)
  obj_1c <- obj
  obj_1c@ExpProfile_cell <- obj@ExpProfile_cell[, 10, drop = FALSE] + 1e13
  obj_1c <- MeDuSA::MeDuSA_VarExplain(obj_1c, n_rlrt_sim = 100L, seed = 42L)
  expect_true(all(is.finite(obj_1c@VarianceExplain$VarExplain)))

  # Reference completely collinear with fixed effects X -> RLRT = 0, p = 1, PVE/Wald = NA
  z_col <- rep(1:3, length.out = G)
  obj_col <- obj
  obj_col@ExpProfile_cell <- matrix(z_col, ncol = 1, dimnames = list(rownames(cnt), "C1"))
  obj_col@covariates <- cbind(intercept = 1, cov1 = z_col)
  obj_col <- MeDuSA::MeDuSA_VarExplain(obj_col, n_rlrt_sim = 100L, seed = 42L)
  expect_equal(unname(obj_col@VarianceExplain$LRT_VarExplain), rep(0, 3))
  expect_equal(unname(obj_col@VarianceExplain$Pval_RLRT), rep(1, 3))
  expect_true(all(is.na(obj_col@VarianceExplain$VarExplain)))
  expect_true(all(!obj_col@VarianceExplain$Wald_Identifiable))

  # n_rlrt_sim = 0 falls back cleanly to asymptotic LRT when test = "lrt", errors for explicit test = "rlrt"
  obj0 <- MeDuSA::MeDuSA_VarExplain(obj, n_rlrt_sim = 0L, test = "lrt")
  expect_true(all(is.na(obj0@VarianceExplain$Pval_RLRT)))
  expect_equal(obj0@VarianceExplain$Pval_LRT, obj0@VarianceExplain$Pval_LRT_asymp)
  expect_equal(obj0@VarianceExplain$Pval_VarExplain, obj0@VarianceExplain$Pval_LRT_asymp)
  expect_error(MeDuSA::MeDuSA_VarExplain(obj, n_rlrt_sim = 0L, test = "rlrt"), "n_rlrt_sim > 0")
  expect_error(MeDuSA::MeDuSA_VarExplain(obj, n_rlrt_sim = 0.9), "non-negative integer")
})

test_that("MANOVA_Pro sample/gene perm, named alignment, RNG isolation, tied eigenspaces, rank-deficiency, and Inf ties", {
  set.seed(123)
  G <- 60; c_n <- 120
  pt <- seq(0, 1, length.out = c_n)
  peaks <- seq(0, 1, length.out = G)
  mu <- exp(-((outer(peaks, pt, "-"))^2) / (2 * 0.15^2)) * 25
  cnt <- matrix(rpois(G * c_n, lambda = as.vector(mu) + 0.5), nrow = G, ncol = c_n,
                dimnames = list(paste0("Gene", seq_len(G)), paste0("Cell", seq_len(c_n))))
  sce <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt, sparse = TRUE))
  ))
  sce$cell_type <- "focal"
  sce$cell_trajectory <- pt

  N <- 12
  cond_true <- rep(c("A", "B"), each = N / 2)
  blk <- rep(seq_len(N / 2), times = 2)
  bulk_mat <- sapply(seq_len(N), function(i) {
    ctr <- if (cond_true[i] == "A") 0.25 else 0.75
    w <- exp(-((pt - ctr)^2) / (2 * 0.12^2)); w <- w / sum(w)
    as.vector(cnt %*% w) + rnorm(G, 0, 0.3)
  })
  rownames(bulk_mat) <- rownames(cnt)
  colnames(bulk_mat) <- paste0("S", seq_len(N))

  obj <- MeDuSA::MeDuSA(bulk_mat, sce, select.ct = "focal", markerGene = rownames(cnt),
                        resolution = 12, model = "gp_map", fractional = TRUE,
                        zeroPolicy = "zero", verbose = FALSE)

  # 1. Partial cross-group shuffle of named condition vector (proves true name alignment, not positional!)
  ord_mix <- c(1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12)
  cond_named_mix <- stats::setNames(cond_true[ord_mix], colnames(bulk_mat)[ord_mix])
  res_pos <- MeDuSA::MANOVA_Pro(obj, condition = cond_true, perm_method = "sample", n_perm = 199L, seed = 42L)
  res_mix <- MeDuSA::MANOVA_Pro(obj, condition = cond_named_mix, perm_method = "sample", n_perm = 199L, seed = 42L)
  expect_equal(res_mix, res_pos)
  expect_true(is.finite(res_mix["Perm_Pval"]) && res_mix["Perm_Pval"] < 0.02)

  # Duplicate names in condition/blocks must error rather than silently picking first
  cond_dup <- stats::setNames(cond_true, c("S1", "S1", paste0("S", 3:N)))
  expect_error(MeDuSA::MANOVA_Pro(obj, condition = cond_dup), "unique")

  # 2. Strict RNG isolation even under Box-Muller normal caching!
  old_kind <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
  RNGkind(normal.kind = "Box-Muller")
  set.seed(777)
  x1 <- rnorm(1)
  x2_expected <- rnorm(1)
  set.seed(777)
  x1_b <- rnorm(1)
  r_before <- .Random.seed
  invisible(MeDuSA::MANOVA_Pro(obj, condition = cond_named_mix, perm_method = "sample", n_perm = 49L, seed = 42L))
  expect_identical(.Random.seed, r_before)
  expect_identical(rnorm(1), x2_expected)

  # 3. Stratified block permutation
  blk_named <- stats::setNames(blk[ord_mix], colnames(bulk_mat)[ord_mix])
  res_blk <- MeDuSA::MANOVA_Pro(obj, condition = cond_named_mix, blocks = blk_named,
                                perm_method = "sample", n_perm = 199L, seed = 42L)
  expect_true(is.finite(res_blk["Perm_Pval"]) && res_blk["Perm_Pval"] < 0.05)

  # 4. Gene-permutation mode with exact identity operator evaluation (zeroPolicy = "zero")
  res_gp <- MeDuSA::MANOVA_Pro(obj, condition = cond_named_mix, perm_method = "gene", n_perm = 19L, seed = 42L)
  expect_equal(unname(res_gp["N_Perm_Failed"]), 0)
  expect_equal(unname(res_gp["N_Perm_Valid"]), 19)
  expect_equal(unname(res_gp["Obs_F_used"]), unname(res_gp["approx F"]), tolerance = 1e-8)
  expect_true(is.finite(res_gp["Perm_Pval"]) && res_gp["Perm_Pval"] > 0 && res_gp["Perm_Pval"] <= 1)
  expect_equal(unname(res_gp["Perm_Pval"]),
               (1 + unname(res_gp["Exceed_Count"])) / (1 + unname(res_gp["N_Perm_Valid"])))

  # 5. Scale invariance (1e-14 abundance scaling) + rank-deficient 2-col coefficients + perfect separation (+Inf)
  obj_tiny <- obj
  obj_tiny@Estimation$cell_state_abundance <- obj@Estimation$cell_state_abundance * 1e-14
  res_tiny <- MeDuSA::MANOVA_Pro(obj_tiny, condition = cond_true, n_perm = 0L)
  expect_equal(unname(res_tiny["approx F"]), unname(res_pos["approx F"]), tolerance = 1e-6)

  # Perfect separation (F = Inf) must count +Inf ties cleanly rather than returning Perm_Pval = NA
  g_sep <- c("A", "A", "A", "A", "A", "B")
  ab_sep <- outer(1:4, as.numeric(g_sep == "B"))
  colnames(ab_sep) <- paste0("P", 1:6)
  rownames(ab_sep) <- paste0("B", 1:4)
  obj_sep <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_sep, TimeBin = 1:4, ModelInfo = list())
  )
  res_sep <- MeDuSA::MANOVA_Pro(obj_sep, degree = 1L, condition = g_sep,
                                perm_method = "sample", n_perm = 199L, seed = 42L)
  expect_true(is.infinite(res_sep["Obs_F_used"]) && res_sep["Obs_F_used"] > 0)
  expect_equal(unname(res_sep["N_Perm_Failed"]), 0)
  expect_true(is.finite(res_sep["Perm_Pval"]) && res_sep["Perm_Pval"] > 0.05 && res_sep["Perm_Pval"] < 0.35)

  # Rank-deficient proportional coefficient columns must reduce cleanly instead of crashing MANOVA
  ab_rk1 <- outer(seq_len(6)^2 + seq_len(6), c(1, 1.2, 0.9, 2.0, 2.1, 1.9))
  colnames(ab_rk1) <- paste0("R", 1:6)
  rownames(ab_rk1) <- paste0("S", 1:6)
  obj_rk1 <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_rk1, TimeBin = 1:6, ModelInfo = list())
  )
  res_rk1 <- MeDuSA::MANOVA_Pro(obj_rk1, degree = 3L, condition = rep(c("A", "B"), each = 3), n_perm = 0L)
  expect_true(is.finite(res_rk1["approx F"]) && res_rk1["approx F"] > 0)

  # 6. Equidistant states tied eigenspace: jointly permuting state order must give identical F!
  M_eq <- 5L
  D_eq <- matrix(1.0, M_eq, M_eq); diag(D_eq) <- 0.0
  ab_eq <- matrix(rnorm(M_eq * 10), nrow = M_eq, ncol = 10,
                  dimnames = list(paste0("St", 1:M_eq), paste0("S", 1:10)))
  ab_eq[1, 6:10] <- ab_eq[1, 6:10] + 4.0
  obj_eq1 <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_eq, TimeBin = NULL,
                      ModelInfo = list(D_bin = D_eq, has_custom_dist = TRUE))
  )
  perm_st <- c(3, 5, 1, 4, 2)
  obj_eq2 <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_eq[perm_st, , drop = FALSE], TimeBin = NULL,
                      ModelInfo = list(D_bin = D_eq[perm_st, perm_st], has_custom_dist = TRUE))
  )
  cond10 <- rep(c("A", "B"), each = 5)
  r_eq1 <- MeDuSA::MANOVA_Pro(obj_eq1, degree = 1L, condition = cond10, n_perm = 0L)
  r_eq2 <- MeDuSA::MANOVA_Pro(obj_eq2, degree = 1L, condition = cond10, n_perm = 0L)
  expect_equal(unname(r_eq1["approx F"]), unname(r_eq2["approx F"]), tolerance = 1e-8)

  # 7. Two-state ordinary slope (M = 2, degree = 1) must be allowed
  ab_2st <- rbind(S1 = c(0.1, 0.2, 0.15, 0.8, 0.85, 0.9), S2 = c(0.9, 0.8, 0.85, 0.2, 0.15, 0.1))
  colnames(ab_2st) <- paste0("C", 1:6)
  obj_2st <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_2st, TimeBin = c(0, 1), ModelInfo = list())
  )
  r_2st <- MeDuSA::MANOVA_Pro(obj_2st, degree = 1L, condition = rep(c("A", "B"), each = 3), n_perm = 0L)
  expect_true(is.finite(r_2st["approx F"]) && r_2st["approx F"] > 10)

  # 8. Zero residual df (3 samples in 3 conditions) must error cleanly (not crash permutation loop)
  ab_3g <- ab_2st[, 1:3, drop = FALSE]
  obj_3g <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_3g, TimeBin = c(0, 1), ModelInfo = list())
  )
  expect_error(MeDuSA::MANOVA_Pro(obj_3g, degree = 1L, condition = c("A", "B", "C"), n_perm = 10L), "residual")

  # 9. Dyadic small-contrast rank-1 abundance around constant 1/8 baseline (exact F = 24, p = 0.00805)
  h_dy <- c(4, 5, 3, 8, 9, 7)
  ab_dy <- 1 / 8 + 2^(-24) * outer(rep(c(-1, 1), 4), h_dy)
  colnames(ab_dy) <- paste0("D", 1:6)
  rownames(ab_dy) <- paste0("B", 1:8)
  obj_dy <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_dy, TimeBin = 1:8, ModelInfo = list())
  )
  r_dy <- MeDuSA::MANOVA_Pro(obj_dy, degree = 3L, condition = rep(c("A", "B"), each = 3), n_perm = 0L)
  expect_equal(unname(r_dy["approx F"]), 24, tolerance = 1e-6)

  # 10. Constant all-zero abundance yields F = 0 and Perm_Pval = 1 cleanly
  ab_z <- matrix(0, nrow = 4, ncol = 6, dimnames = list(paste0("B", 1:4), paste0("Z", 1:6)))
  obj_z <- methods::new("MeDuSA_Object",
    Estimation = list(cell_state_abundance = ab_z, TimeBin = 1:4, ModelInfo = list())
  )
  r_z <- MeDuSA::MANOVA_Pro(obj_z, degree = 2L, condition = rep(c("A", "B"), each = 3),
                            perm_method = "sample", n_perm = 29L, seed = 42L)
  expect_equal(unname(r_z["approx F"]), 0)
  expect_equal(unname(r_z["Perm_Pval"]), 1)

  # 11. Multi-D (2D spatial coords) centered kernel MANOVA_Pro
  coords2d <- cbind(x = pt, y = sin(pi * pt))
  rownames(coords2d) <- colnames(sce)
  obj_2d <- MeDuSA::MeDuSA(bulk_mat, sce, select.ct = "focal", markerGene = rownames(cnt),
                           resolution = 10, coords = coords2d, model = "gp_map",
                           fractional = TRUE, verbose = FALSE)
  res_2d <- MeDuSA::MANOVA_Pro(obj_2d, condition = cond_named_mix, perm_method = "sample", n_perm = 199L, seed = 42L)
  expect_true(is.finite(res_2d["Perm_Pval"]) && res_2d["Perm_Pval"] < 0.02)
})
