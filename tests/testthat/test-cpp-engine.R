test_that("Spectral 1D REML solves extreme-ratio and pure-random-effect boundary cases", {
  # Extreme variance ratio: X = e_3, lam = (1, 1e-18, 1), y = (1, 1e-7, 0)
  # Analytical optimum is at tau ~ 1e14
  X1 <- matrix(c(0, 0, 1), ncol = 1)
  lam1 <- c(1, 1e-18, 1)
  y1 <- matrix(c(1, 1e-7, 0), ncol = 1)
  fit1 <- MeDuSA:::spectral_reml_batch_cpp(y1, X1, lam1)
  expect_true(fit1$ok[1])

  eval_dense_logL <- function(sg2, se2, y, X, lam) {
    Vi <- diag(1 / (sg2 * lam + se2))
    XtViX <- t(X) %*% Vi %*% X
    P <- Vi - Vi %*% X %*% solve(XtViX) %*% t(X) %*% Vi
    -0.5 * (sum(log(sg2 * lam + se2)) + as.numeric(determinant(XtViX, logarithm = TRUE)$modulus) +
              as.numeric(t(y) %*% P %*% y))
  }
  ll_true <- eval_dense_logL(1.0, 1e-14, y1[, 1], X1, lam1)
  expect_gt(fit1$logL[1], ll_true - 1e-6)
  expect_equal(fit1$sg2[1] / fit1$se2[1], 1e14, tolerance = 1e-2)

  # Upper boundary: X = e_3, lam = (1, 4, 1), y = (0, 1, 0) => exact h2 = 1 (se2 = 0)
  lam2 <- c(1, 4, 1)
  y2 <- matrix(c(0, 1, 0), ncol = 1)
  fit2 <- MeDuSA:::spectral_reml_batch_cpp(y2, X1, lam2)
  expect_true(fit2$ok[1])
  expect_true(fit2$at_upper[1])
  expect_equal(fit2$se2[1], 0.0, tolerance = 1e-14)
  expect_equal(fit2$sg2[1], 1 / 8, tolerance = 1e-10)
  ll_bdy <- -0.5 * (log(1 * 1 / 8) + log(4 * 1 / 8) + 2)
  expect_equal(fit2$logL[1], ll_bdy, tolerance = 1e-10)
})

test_that("Rank-deficient X, y=0 failure, unidentifiable GLS state, and backward reml() validation", {
  set.seed(101)
  G <- 50; c_n <- 80
  x <- rnorm(G)
  X_full <- cbind(1, x)
  X_def  <- cbind(1, x, 2 * x)
  Z <- matrix(abs(rnorm(G * c_n, 2, 1)), G, c_n)
  y <- as.vector(Z %*% runif(c_n)) + 3 * x + rnorm(G, 0, 1)
  A <- tcrossprod(Z) / c_n
  eig <- eigen(0.5 * (A + t(A)), symmetric = TRUE)
  U <- eig$vectors; lam <- pmax(eig$values, 0)

  f_full <- MeDuSA:::spectral_reml_batch_cpp(crossprod(U, matrix(y, ncol = 1)), crossprod(U, X_full), lam)
  f_def  <- MeDuSA:::spectral_reml_batch_cpp(crossprod(U, matrix(y, ncol = 1)), crossprod(U, X_def), lam)
  expect_equal(f_full$rank_X, 2L)
  expect_equal(f_def$rank_X, 2L)
  expect_equal(f_def$df, f_full$df)
  expect_equal(f_def$sg2, f_full$sg2, tolerance = 1e-10)
  expect_equal(f_def$se2, f_full$se2, tolerance = 1e-10)

  # y = 0 must fail cleanly with ok == FALSE and NA variances
  f_zero <- MeDuSA:::spectral_reml_batch_cpp(matrix(0, G, 1), crossprod(U, X_full), lam)
  expect_false(f_zero$ok[1])
  expect_true(is.na(f_zero$sg2[1]))

  # Unidentifiable GLS state e_m in col(X) must yield NA instead of numerical blowup
  E_test <- cbind(in_X = x, valid = rnorm(G))
  gls <- MeDuSA:::spectral_gls_batch_cpp(
    crossprod(U, matrix(y, ncol = 1)), crossprod(U, X_full), crossprod(U, E_test),
    f_full$sg2, f_full$se2, lam
  )
  expect_false(gls$identifiable[1, 1])
  expect_true(is.na(gls$beta[1, 1]))
  expect_true(gls$identifiable[2, 1])

  # Verify valid state matches independent dense GLS to machine precision
  V_d <- f_full$sg2[1] * A + f_full$se2[1] * diag(G)
  Vi <- solve(V_d)
  P <- Vi - Vi %*% X_full %*% solve(t(X_full) %*% Vi %*% X_full) %*% t(X_full) %*% Vi
  beta_oracle <- as.numeric(t(E_test[, 2]) %*% P %*% y) / as.numeric(t(E_test[, 2]) %*% P %*% E_test[, 2])
  se_oracle   <- sqrt(1 / as.numeric(t(E_test[, 2]) %*% P %*% E_test[, 2]))
  expect_equal(gls$beta[2, 1], beta_oracle, tolerance = 1e-12)
  expect_equal(gls$se[2, 1], se_oracle, tolerance = 1e-12)

  # Backward-compatible reml() matches spectral REML and validates Z list & S dimensions
  S <- diag(c_n)
  r1 <- MeDuSA::reml(c(1e-3, 1e-3), X_full, y, list(Z), 100L, S)
  expect_equal(r1[[2]][1, 1], f_full$sg2[1], tolerance = 1e-10)
  expect_equal(r1[[2]][2, 1], f_full$se2[1], tolerance = 1e-10)
  expect_error(MeDuSA::reml(c(1e-3, 1e-3), X_full, y, list(Z, Z), 100L, S))
  expect_error(MeDuSA::reml(c(1e-3, 1e-3), X_full, y, list(Z), 100L, diag(5)))
})

test_that("Zero-signal coherence, dense-oracle GP-BLUP/SE, and negative-gain deshrink guard", {
  set.seed(2026)
  G <- 45; M <- 8; c_n <- 80
  X <- cbind(1, rnorm(G))
  E <- matrix(abs(rnorm(G * M, 3, 1)), G, M, dimnames = list(paste0("G", 1:G), paste0("S", 1:M)))
  D <- as.matrix(stats::dist(seq(0, 1, length.out = M)))
  K <- exp(-D / 0.25)
  Z_perp <- matrix(rnorm(G * c_n, 0, 0.5), G, c_n)
  w_true <- c(0, 0, 0.2, 0.5, 0.3, 0, 0, 0)
  y <- as.vector(X %*% c(1.5, -0.8) + E %*% w_true + rnorm(G, 0, 0.3))

  # Zero-signal boundary c_w == 0 returns exact zero raw BLUP and zero SE (score_dir separate)
  A_sig <- (E %*% K %*% t(E)) / M
  eig <- eigen(0.5 * (A_sig + t(A_sig)), symmetric = TRUE)
  U <- eig$vectors; lam <- pmax(eig$values, 0)
  gp0 <- MeDuSA:::spectral_gp_blup_batch_cpp(
    crossprod(U, matrix(y, ncol = 1)), crossprod(U, X), crossprod(U, E),
    K, c(0.0), c(2.0), lam, c(0.0)
  )
  expect_true(gp0$zero_signal[1])
  expect_equal(as.vector(gp0$w_blup), rep(0.0, M), tolerance = 1e-15)
  expect_equal(as.vector(gp0$w_deshrunk), rep(0.0, M), tolerance = 1e-15)
  expect_equal(as.vector(gp0$post_se), rep(0.0, M), tolerance = 1e-15)
  expect_gt(sum(abs(gp0$score_dir[, 1])), 0)

  # Dense oracle match for Two-Component GP-BLUP & posterior SD
  sg2 <- 2.5; se2 <- 0.4; ah <- 0.3
  A_het <- tcrossprod(Z_perp) / c_n
  tr_sig <- mean(diag(A_sig)); tr_het <- mean(diag(A_het))
  A_tot <- A_sig / tr_sig + ah * (A_het / tr_het)
  eig_t <- eigen(0.5 * (A_tot + t(A_tot)), symmetric = TRUE)
  Ut <- eig_t$vectors; lamt <- pmax(eig_t$values, 0)
  c_w <- sg2 / (M * tr_sig)
  gp1 <- MeDuSA:::spectral_gp_blup_batch_cpp(
    crossprod(Ut, matrix(y, ncol = 1)), crossprod(Ut, X), crossprod(Ut, E),
    K, c(sg2), c(se2), lamt, c(c_w)
  )
  C_mat <- c_w * K
  R_mat <- se2 * diag(G) + sg2 * ah * (A_het / tr_het)
  V_mat <- E %*% C_mat %*% t(E) + R_mat
  Vi <- solve(V_mat)
  P_V <- Vi - Vi %*% X %*% solve(t(X) %*% Vi %*% X) %*% t(X) %*% Vi
  w_oracle  <- as.vector(C_mat %*% t(E) %*% P_V %*% y)
  se_oracle <- sqrt(pmax(diag(C_mat - C_mat %*% t(E) %*% P_V %*% E %*% C_mat), 0))
  expect_equal(as.vector(gp1$w_blup), unname(w_oracle), tolerance = 1e-11)
  expect_equal(as.vector(gp1$post_se), unname(se_oracle), tolerance = 1e-11)

  # Negative-gain deshrink case must return NA (not 1e18 blowup)
  v_dir <- rnorm(G); v_dir <- v_dir - mean(v_dir)
  E_neg <- cbind(10 + v_dir, 10 - 2 * v_dir)
  K2 <- diag(2)
  A2 <- (E_neg %*% K2 %*% t(E_neg)) / 2
  e2 <- eigen(0.5 * (A2 + t(A2)), symmetric = TRUE)
  gp_neg <- MeDuSA:::spectral_gp_blup_batch_cpp(
    crossprod(e2$vectors, matrix(rnorm(G), ncol = 1)),
    crossprod(e2$vectors, matrix(1, G, 1)),
    crossprod(e2$vectors, E_neg),
    K2, c(1.0), c(1.0), pmax(e2$values, 0), c(0.5)
  )
  expect_false(gp_neg$deshrink_ok[1, 1])
  expect_true(is.na(gp_neg$w_deshrunk[1, 1]))
})

test_that("Crainiceanu-Ruppert finite-sample RLRT spectrum and scale-invariant Fisher Wald", {
  # Rank-1 design: d = 3 residual contrasts -> null atom at 0 is 1/sqrt(3) ~ 0.577
  X <- matrix(c(0, 0, 0, 1), ncol = 1)
  lam_r1 <- c(3, 0, 0, 0)
  set.seed(77)
  Y_null <- matrix(rnorm(4 * 200), 4, 200)
  ve <- MeDuSA:::spectral_var_explain_cpp(Y_null, X, lam_r1, n_rlrt_sim = 2000L, seed = 42L)
  zero_frac <- mean(ve$lrt == 0)
  expect_gt(zero_frac, 0.50)
  expect_lt(abs(zero_frac - 1 / sqrt(3)), 0.08)

  # Flat covariance A = I on error contrasts => unidentifiable Wald (NA), NOT 0
  ve_flat <- MeDuSA:::spectral_var_explain_cpp(Y_null[, 1:5, drop = FALSE], X, rep(1, 4), n_rlrt_sim = 0L)
  expect_false(any(ve_flat$wald_identifiable))
  expect_true(all(is.na(ve_flat$wald)))
})

test_that("Dynamic upper bracket expansion, singular unbounded detection, scale invariance, and M==0 safety", {
  # No fixed effects, lam = c(1, 0), y = c(1, 1e-10) -> analytic optimum se2 = 1e-20 (eta ~ 45.36 > 40)
  X0 <- matrix(numeric(0), nrow = 2, ncol = 0)
  f_ext <- MeDuSA:::spectral_reml_batch_cpp(matrix(c(1, 1e-10), ncol = 1), X0, c(1, 0))
  expect_true(f_ext$ok[1])
  expect_false(f_ext$at_upper[1])
  expect_equal(f_ext$se2[1] / 1e-20, 1.0, tolerance = 1e-3)
  expect_equal(f_ext$sg2[1], 1.0, tolerance = 1e-3)

  # Singular unbounded case y = c(1, 0), lam = c(1, 0) -> ok == FALSE & singular_unbounded == TRUE
  f_unb <- MeDuSA:::spectral_reml_batch_cpp(matrix(c(1, 0), ncol = 1), X0, c(1, 0))
  expect_false(f_unb$ok[1])
  expect_true(f_unb$singular_unbounded[1])
  expect_true(is.na(f_unb$lrt[1]))

  # Scale invariance under lam * 1e-32 and column equilibration on X = cbind(1e12*e1, e2)
  f_base <- MeDuSA:::spectral_reml_batch_cpp(matrix(c(0, 1), ncol = 1), X0, c(1, 4))
  f_tiny <- MeDuSA:::spectral_reml_batch_cpp(matrix(c(0, 1), ncol = 1), X0, c(1, 4) * 1e-32)
  expect_true(f_tiny$ok[1])
  expect_true(f_tiny$at_upper[1])
  expect_equal(f_tiny$se2[1], 0.0, tolerance = 1e-15)
  expect_equal(f_tiny$sg2[1] * 1e-32, f_base$sg2[1], tolerance = 1e-10)

  X_unbal <- cbind(c(1e12, 0, 0, 0), c(0, 1, 0, 0))
  f_unbal <- MeDuSA:::spectral_reml_batch_cpp(matrix(c(1, 2, 3, 4), ncol = 1), X_unbal, c(1, 2, 3, 4))
  expect_equal(f_unbal$rank_X, 2L)

  # Extreme-ratio positive diagonal variance v = (1, 1e-16) remains valid in GLS & c_w = 0 GP-BLUP
  gls_ext <- MeDuSA:::spectral_gls_batch_cpp(
    matrix(c(2.0, 5.0), ncol = 1), X0, matrix(c(0, 1), ncol = 1),
    c(1.0), c(1e-16), c(1.0, 0.0)
  )
  expect_true(gls_ext$identifiable[1, 1])
  expect_equal(gls_ext$beta[1, 1], 5.0, tolerance = 1e-12)
  expect_equal(gls_ext$se[1, 1], 1e-8, tolerance = 1e-12)

  # M == 0 returns empty 0 x N outputs cleanly without crashing
  gp_empty <- MeDuSA:::spectral_gp_blup_batch_cpp(
    matrix(c(1, 2, 3), ncol = 1), matrix(1, 3, 1),
    matrix(numeric(0), 3, 0), matrix(numeric(0), 0, 0),
    c(1.0), c(1.0), c(1, 2, 3), c(0.5)
  )
  expect_equal(dim(gp_empty$w_blup), c(0L, 1L))

  # Flat spectrum reports unidentifiable var_exp = NA, plus exact RLRT p-value and Wald check
  X4 <- matrix(c(0, 0, 0, 1), ncol = 1)
  ve_flat2 <- MeDuSA:::spectral_var_explain_cpp(matrix(c(1, 2, 3, 4), ncol = 1), X4, rep(1, 4), n_rlrt_sim = 100L)
  expect_true(is.na(ve_flat2$var_exp[1]))
  expect_equal(ve_flat2$lrt[1], 0.0)
  expect_equal(ve_flat2$n_rlrt_sim, 0L)

  # Exact analytical check on rank-1 design: y = (2, 1, 1, 0), lam = (3, 0, 0, 0), X = e_4
  # Exact LRT = log(2), exact upper-tail RLRT p-value ~ 0.18350, exact Fisher Wald = 3/11
  ve_exact <- MeDuSA:::spectral_var_explain_cpp(matrix(c(2, 1, 1, 0), ncol = 1), X4, c(3, 0, 0, 0),
                                                n_rlrt_sim = 4000L, seed = 42L)
  expect_equal(ve_exact$n_rlrt_sim, 4000L)
  expect_equal(ve_exact$lrt[1], log(2), tolerance = 1e-10)
  expect_lt(abs(ve_exact$pval_rlrt[1] - 0.18350), 0.02)
  expect_equal(ve_exact$wald[1], 3 / 11, tolerance = 1e-7)
})

test_that("Exact-fit y in col(X), high-ratio contrast spectrum LRT, and large-c_w GP posterior variance", {
  # y in col(X) must fail cleanly instead of returning roundoff se2 ~ 1e-32
  f_colx <- MeDuSA:::spectral_reml_batch_cpp(matrix(c(1, 1, 1), ncol = 1), matrix(c(1, 1, 1), ncol = 1), c(1, 2, 4))
  expect_false(f_colx$ok[1])

  # X = e3, lam = (1, 4, 1e12), y = e2 -> residual eigenvalues ratio 4, exact LRT = log(4)
  ve_hi <- MeDuSA:::spectral_var_explain_cpp(matrix(c(0, 1, 0), ncol = 1), matrix(c(0, 0, 1), ncol = 1),
                                             c(1, 4, 1e12), n_rlrt_sim = 0L)
  expect_equal(ve_hi$lrt[1], log(4), tolerance = 1e-8)

  # Large c_w = 1e160 with E = 1e-80 * e1 must not overflow c_w^2 to zero posterior SE
  gp_big <- MeDuSA:::spectral_gp_blup_batch_cpp(
    matrix(c(1, 0), ncol = 1), matrix(numeric(0), 2, 0),
    matrix(c(1e-80, 0), ncol = 1), matrix(1.0, 1, 1),
    c(1.0), c(1.0), c(1.0, 0.0), c(1e160)
  )
  expect_equal(gp_big$post_se[1, 1] / sqrt(5e159), 1.0, tolerance = 1e-10)
})

test_that("Legacy compatibility exports MeDuSA::reml and MeDuSA::Decov are exported", {
  expect_true(is.function(MeDuSA::reml))
  expect_true(is.function(MeDuSA::Decov))
})
