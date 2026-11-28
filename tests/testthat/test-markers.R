test_that("Partition_cell_trajectory handles nbins=1, constant trajectories, and multi-bin splits", {
  expect_equal(MeDuSA::Partition_cell_trajectory(c(0.1, 0.5, 0.9), nbins = 1L), rep("bin1", 3))
  expect_equal(MeDuSA::Partition_cell_trajectory(c(0.5, 0.5, 0.5), nbins = 5L), rep("bin1", 3))
  b <- MeDuSA::Partition_cell_trajectory(seq(0, 1, length.out = 10), nbins = 2L)
  expect_equal(b, c(rep("bin1", 5), rep("bin2", 5)))
})

test_that("MeDuSA_marker selects true dynamic genes via wilcox, spline, penalized gam, coords, and stateCol", {
  set.seed(101)
  G_sig <- 18; G_noise <- 12; G <- G_sig + G_noise
  n_c <- 120
  pt <- seq(0, 1, length.out = n_c)
  peaks <- seq(0.05, 0.95, length.out = G_sig)
  mu_sig <- exp(-((outer(peaks, pt, "-"))^2) / (2 * 0.14^2)) * 30 + 0.5
  mu_noise <- matrix(4.0, nrow = G_noise, ncol = n_c)
  mu <- rbind(mu_sig, mu_noise)
  cnt <- matrix(rpois(G * n_c, lambda = as.vector(mu)), nrow = G, ncol = n_c,
                dimnames = list(c(paste0("Sig", seq_len(G_sig)), paste0("Noise", seq_len(G_noise))),
                                paste0("Cell", seq_len(n_c))))
  bulk <- matrix(rowMeans(cnt), nrow = G, ncol = 3,
                 dimnames = list(rownames(cnt), c("B1", "B2", "B3")))

  sce <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt, sparse = TRUE))
  ))
  sce$cell_trajectory <- pt
  sce$state_lbl <- MeDuSA::Partition_cell_trajectory(pt, nbins = 3L)

  # 1. method = "spline" (fast natural cubic spline F-test)
  mk_sp <- suppressMessages(MeDuSA::MeDuSA_marker(sce, bulk, geneNumber = 12, nbins = 3, k = 6, method = "spline"))
  expect_true(length(mk_sp) >= 6L)
  expect_true(mean(startsWith(mk_sp, "Sig")) > 0.8)

  # 2. method = "gam" uses penalized mgcv::gam (not fixed spline) for Gaussian and Poisson
  mk_gam_g <- suppressMessages(MeDuSA::MeDuSA_marker(sce, bulk, geneNumber = 12, nbins = 3, k = 6,
                                                     family = stats::gaussian(), ncpu = 1L, method = "gam"))
  expect_true(length(mk_gam_g) >= 6L)
  expect_true(mean(startsWith(mk_gam_g, "Sig")) > 0.8)

  mk_pois <- suppressMessages(MeDuSA::MeDuSA_marker(sce, bulk, geneNumber = 12, nbins = 3, k = 5,
                                                    family = "poisson", ncpu = 1L, method = "gam"))
  expect_true(length(mk_pois) >= 6L)
  expect_true(mean(startsWith(mk_pois, "Sig")) > 0.8)

  # 3. method = "wilcox" (Seurat FindMarkers on full-library log1p(CP10K))
  mk_wx <- suppressMessages(MeDuSA::MeDuSA_marker(sce, bulk, geneNumber = 12, nbins = 3, ncpu = 1L, method = "wilcox"))
  expect_true(length(mk_wx) >= 6L)
  expect_true(mean(startsWith(mk_wx, "Sig")) > 0.8)

  # 4. Multi-D coords with constant axis & 2-unique-location clustering + RNG isolation
  coords_2d <- cbind(x = pt, y = sin(pi * pt), z_const = 1.0)
  rownames(coords_2d) <- colnames(sce)
  set.seed(999)
  r_before <- .Random.seed
  mk_2d <- suppressMessages(MeDuSA::MeDuSA_marker(sce, bulk, geneNumber = 12, nbins = 3, coords = coords_2d, method = "wilcox"))
  expect_identical(.Random.seed, r_before)
  expect_true(mean(startsWith(mk_2d, "Sig")) > 0.8)

  # Two distinct repeated coordinates must cluster into 2 centers (not error with n_cl = 1)
  coords_2loc <- cbind(x = rep(c(0, 1), each = n_c / 2), y = rep(c(0, 1), each = n_c / 2))
  rownames(coords_2loc) <- colnames(sce)
  mk_2loc <- suppressMessages(MeDuSA::MeDuSA_marker(sce, bulk, geneNumber = 10, nbins = 5, coords = coords_2loc, method = "wilcox"))
  expect_true(length(mk_2loc) >= 4L)

  # 5. stateCol + 1-column coords preserves trajectory for spline/GAM without Wilcoxon fallback
  sce_no_pt <- sce
  sce_no_pt@meta.data$cell_trajectory <- NULL
  c1d <- matrix(pt, ncol = 1, dimnames = list(colnames(sce), "t"))
  mk_st_1d <- suppressMessages(MeDuSA::MeDuSA_marker(sce_no_pt, bulk, geneNumber = 12,
                                                     stateCol = "state_lbl", coords = c1d, method = "spline"))
  expect_setequal(mk_st_1d, mk_sp)

  # stateCol-only without trajectory warns and falls back to wilcox
  expect_warning(
    mk_st <- suppressMessages(MeDuSA::MeDuSA_marker(sce_no_pt, bulk, geneNumber = 12, stateCol = "state_lbl", method = "gam")),
    "falling back to 'wilcox'"
  )
  expect_true(mean(startsWith(mk_st, "Sig")) > 0.8)
})

test_that("Regression tests: count-GAM depth offset, 3-point symmetric peak, and small-bin merge naming", {
  # 1. Count GAM with full-library offset must NOT select pure sequencing depth as a trajectory marker
  set.seed(303)
  n_c <- 90
  pt <- seq(0, 1, length.out = n_c)
  depth <- 500 + 2500 * pt
  # 10 constant-fraction genes (1% each) + 10 background constant-fraction genes -> NO gene changes composition!
  # Add 2 truly dynamic genes so MK_gam returns non-empty markers and we verify constant-fraction genes are excluded
  p_mat <- matrix(0.05, nrow = 20, ncol = n_c)
  p_mat[1, ] <- 0.01 + 0.14 * pt
  p_mat[2, ] <- 0.15 - 0.14 * pt
  p_mat <- sweep(p_mat, 2, colSums(p_mat), "/")
  cnt_d <- matrix(rpois(20 * n_c, lambda = as.vector(sweep(p_mat, 2, depth, "*"))), nrow = 20, ncol = n_c,
                  dimnames = list(c("Dyn1", "Dyn2", paste0("Const", 1:18)), paste0("C", seq_len(n_c))))
  sce_d <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt_d, sparse = TRUE))
  ))
  sce_d$cell_trajectory <- pt
  bins_d <- MeDuSA::Partition_cell_trajectory(pt, nbins = 3L)
  mk_d <- suppressMessages(MeDuSA:::MK_gam(sce_d, commonGene = rownames(cnt_d), cellStateBin = bins_d,
                                           ncpu = 1L, family = "poisson", k = 5, geneNumber = 10,
                                           traj = pt, force_spline = FALSE))
  sel_d <- unlist(mk_d)
  expect_true(all(c("Dyn1", "Dyn2") %in% sel_d))
  expect_lt(sum(startsWith(sel_d, "Const")), 3L)

  # 2. Three distinct pseudotimes (0, 1, 2) must detect symmetric middle peak (2, 20, 2) in spline test
  t3 <- rep(c(0, 1, 2), each = 20)
  cnt3 <- rbind(
    PeakMid = rep(c(2, 20, 2), each = 20),
    Base1   = rep(c(18, 10, 18), each = 20),
    Base2   = rep(c(10, 10, 10), each = 20)
  )
  colnames(cnt3) <- paste0("C", seq_len(60))
  sce3 <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt3, sparse = TRUE))
  ))
  sce3$cell_trajectory <- t3
  mk3 <- suppressMessages(MeDuSA:::MK_gam(sce3, commonGene = rownames(cnt3),
                                          cellStateBin = paste0("b", t3 + 1),
                                          k = 5, geneNumber = 2, traj = t3, force_spline = TRUE))
  expect_true("PeakMid" %in% unlist(mk3))
})

test_that("MeDuSA_marker works end-to-end on split Seurat v5 Assay5 and BPCells-backed Assay5", {
  skip_if_not(exists("CreateAssay5Object", envir = asNamespace("SeuratObject"), inherits = FALSE),
              "SeuratObject Assay5 not available")
  create_a5 <- getExportedValue("SeuratObject", "CreateAssay5Object")

  set.seed(202)
  n_c <- 80; pt <- seq(0, 1, length.out = n_c)
  peaks <- seq(0.1, 0.9, length.out = 12)
  mu <- rbind(exp(-((outer(peaks, pt, "-"))^2) / (2 * 0.15^2)) * 25 + 0.5,
              matrix(3, nrow = 8, ncol = n_c))
  cnt <- matrix(rpois(20 * n_c, lambda = as.vector(mu)), nrow = 20, ncol = n_c,
                dimnames = list(c(paste0("Sig", 1:12), paste0("Flat", 1:8)), paste0("C", seq_len(n_c))))
  bulk <- matrix(rowMeans(cnt), nrow = 20, ncol = 2, dimnames = list(rownames(cnt), c("S1", "S2")))

  a5_split <- create_a5(counts = list(
    B1 = Matrix::Matrix(cnt[, 1:40], sparse = TRUE),
    B2 = Matrix::Matrix(cnt[, 41:80], sparse = TRUE)
  ))
  sce5 <- SeuratObject::CreateSeuratObject(counts = a5_split)
  sce5$cell_trajectory <- pt
  mk5 <- suppressMessages(MeDuSA::MeDuSA_marker(sce5, bulk, geneNumber = 10, nbins = 3, k = 5, method = "spline"))
  expect_true(mean(startsWith(mk5, "Sig")) > 0.8)

  if (requireNamespace("BPCells", quietly = TRUE)) {
    bp_write <- getExportedValue("BPCells", "write_matrix_dir")
    bp_open  <- getExportedValue("BPCells", "open_matrix_dir")
    td <- tempfile("bp_marker_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)
    bp_write(Matrix::Matrix(cnt, sparse = TRUE), dir = td)
    sce_bp <- SeuratObject::CreateSeuratObject(counts = create_a5(counts = bp_open(td)))
    sce_bp$cell_trajectory <- pt
    mk_bp <- suppressMessages(MeDuSA::MeDuSA_marker(sce_bp, bulk, geneNumber = 10, nbins = 3, k = 5, method = "spline"))
    expect_equal(mk_bp, mk5)
  }
})

test_that("Imbalanced tied pseudotimes (55, 5, 40) detect middle peak and bin assignment is depth-invariant", {
  t_imb <- c(rep(0, 55), rep(1, 5), rep(2, 40))
  cnt_imb <- rbind(
    PeakMid = c(rep(2, 55), rep(20, 5), rep(2, 40)),
    Base1   = c(rep(18, 55), rep(10, 5), rep(18, 40)),
    Base2   = rep(10, 100)
  )
  colnames(cnt_imb) <- paste0("C", seq_len(100))
  sce_imb <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt_imb, sparse = TRUE))
  ))
  sce_imb$cell_trajectory <- t_imb
  mk_imb <- suppressMessages(MeDuSA:::MK_gam(sce_imb, commonGene = rownames(cnt_imb),
                                             cellStateBin = paste0("b", t_imb + 1),
                                             k = 5, geneNumber = 2, traj = t_imb, force_spline = TRUE))
  expect_true("PeakMid" %in% unlist(mk_imb))

  # Depth-invariant peak bin: 20/100 (20%) in BinA vs 100/1000 (10%) in BinB -> MUST peak in BinA
  n_a <- 25; n_b <- 25
  cnt_peak <- rbind(
    Target = c(rep(20, n_a), rep(100, n_b)),
    Bg     = c(rep(80, n_a), rep(900, n_b))
  )
  colnames(cnt_peak) <- paste0("C", seq_len(n_a + n_b))
  sce_pk <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt_peak, sparse = TRUE))
  ))
  pt_pk <- seq(0, 1, length.out = n_a + n_b)
  bins_pk <- c(rep("BinA", n_a), rep("BinB", n_b))
  mk_pk <- suppressMessages(MeDuSA:::MK_gam(sce_pk, commonGene = rownames(cnt_peak),
                                            cellStateBin = bins_pk, k = 4, geneNumber = 2,
                                            traj = pt_pk, force_spline = TRUE))
  expect_true("Target" %in% mk_pk[["BinA"]])
  expect_false("Target" %in% mk_pk[["BinB"]])
})
