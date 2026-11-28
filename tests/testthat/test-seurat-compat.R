test_that("Plain matrix extraction, factor IDs, count validation, and .fast_group_means work cleanly", {
  set.seed(1)
  G <- 10; c_n <- 6
  cnt <- matrix(seq_len(G * c_n), nrow = G, ncol = c_n,
                dimnames = list(paste0("G", seq_len(G)), paste0("C", seq_len(c_n))))
  sp_cnt <- Matrix::Matrix(cnt, sparse = TRUE)

  # Character and factor identifiers select exact requested names (never factor integer codes)
  m_char <- MeDuSA:::.get_expr_matrix(sp_cnt, features = c("G5", "G2"), cells = c("C6", "C3"))
  m_fac  <- MeDuSA:::.get_expr_matrix(sp_cnt, features = factor(c("G5", "G2")), cells = factor(c("C6", "C3")))
  expect_equal(rownames(m_fac), c("G5", "G2"))
  expect_equal(colnames(m_fac), c("C6", "C3"))
  expect_equal(as.matrix(m_fac), as.matrix(m_char))
  expect_equal(as.matrix(m_fac), cnt[c("G5", "G2"), c("C6", "C3")])

  # Single-element factor cell on C1..C3 selects C3, NOT C1
  m_c3 <- MeDuSA:::.get_expr_matrix(sp_cnt[, 1:3], cells = factor("C3"))
  expect_equal(colnames(m_c3), "C3")
  expect_equal(as.matrix(m_c3), cnt[, "C3", drop = FALSE])

  # Missing feature / cell and non-finite numeric indices error cleanly without warnings
  expect_error(MeDuSA:::.get_expr_matrix(sp_cnt, features = factor("MISSING")))
  expect_error(MeDuSA:::.get_expr_matrix(sp_cnt, cells = factor("MISSING")))
  expect_error(MeDuSA:::.get_expr_matrix(sp_cnt, cells = Inf), "finite")
  expect_error(MeDuSA:::.get_expr_matrix(sp_cnt, cells = 1e20), "bounds")

  # Regression: dense Matrix (dgeMatrix) normalizes identically to base matrix
  base_d <- matrix(1:6, nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2", "C3")))
  dge_m  <- Matrix::Matrix(base_d, sparse = FALSE)
  expect_true(inherits(dge_m, "dgeMatrix"))
  ln_base <- MeDuSA:::.get_lognorm_matrix(base_d)
  ln_dge  <- MeDuSA:::.get_lognorm_matrix(dge_m)
  expect_equal(as.matrix(ln_dge), as.matrix(ln_base), tolerance = 1e-12)
  dge_neg <- Matrix::Matrix(matrix(c(1, -1, 2, 3), 2, dimnames = list(c("G1", "G2"), c("C1", "C2"))), sparse = FALSE)
  expect_error(MeDuSA:::.get_lognorm_matrix(dge_neg), "negative")

  # Regression: attribute partial matching must NOT certify raw counts as log1p(CP10K)
  m_partial <- matrix(c(1, 1), nrow = 2, ncol = 1, dimnames = list(c("G1", "G2"), "C1"))
  attr(m_partial, "log1p_cp10k_candidate") <- TRUE
  ln_partial <- MeDuSA:::.get_lognorm_matrix(m_partial)
  expect_equal(as.numeric(ln_partial), rep(log1p(5000), 2), tolerance = 1e-12)

  # Pattern sparse matrix (ngCMatrix, no 'x' slot) + zero-library column
  m_ng <- Matrix::sparseMatrix(i = 1L, j = 1L, dims = c(2L, 2L),
                               dimnames = list(c("G1", "G2"), c("C1", "C2")))
  expect_true(inherits(m_ng, "ngCMatrix"))
  ln_ng <- MeDuSA:::.get_lognorm_matrix(m_ng)
  expect_equal(as.matrix(ln_ng),
               matrix(c(log1p(1e4), 0, 0, 0), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2"))),
               tolerance = 1e-12)

  # Non-finite values, negative counts, and library-sum overflow MUST be rejected
  m_inf <- matrix(c(1, Inf, 2, 0), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  expect_error(MeDuSA:::.get_lognorm_matrix(m_inf), "non-finite")
  m_nan <- matrix(c(1, NaN, 2, 0), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  expect_error(MeDuSA:::.get_lognorm_matrix(m_nan), "non-finite")
  m_ovf <- matrix(c(1e308, 1e308, 1, 1), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  expect_error(MeDuSA:::.get_lognorm_matrix(m_ovf), "non-finite")
  m_neg <- matrix(c(1, -1, 2, 0), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  expect_error(MeDuSA:::.get_lognorm_matrix(m_neg), "negative")

  # Provenance attribute on plain matrix survives cell subsetting
  m_prov <- as.matrix(ln_ng)
  attr(m_prov, "log1p_cp10k") <- TRUE
  ln_prov_sub <- MeDuSA:::.get_lognorm_matrix(m_prov, cells = "C1")
  expect_true(isTRUE(attr(ln_prov_sub, "log1p_cp10k", exact = TRUE)))
  expect_equal(dimnames(ln_prov_sub), list(c("G1", "G2"), "C1"))
  expect_equal(as.numeric(ln_prov_sub), as.numeric(as.matrix(ln_ng)[, "C1"]), tolerance = 1e-12)

  # .fast_group_means exact match and custom ordering
  grp <- c("B", "A", "C", "B", "A", "C")
  gm <- MeDuSA:::.fast_group_means(sp_cnt, grp, group_order = c("A", "B", "C"))
  expect_equal(colnames(gm), c("A", "B", "C"))
  expect_equal(gm[, "A"], rowMeans(cnt[, grp == "A"]), tolerance = 1e-12)
  expect_equal(gm[, "B"], rowMeans(cnt[, grp == "B"]), tolerance = 1e-12)

  # Regression: interior NA group label must not shift means into wrong columns
  mat_na <- matrix(c(2, 7, 10), nrow = 1, dimnames = list("G1", c("C1", "C2", "C3")))
  gm_na <- MeDuSA:::.fast_group_means(mat_na, c("A", NA, "B"))
  expect_equal(colnames(gm_na), c("A", "B"))
  expect_equal(as.numeric(gm_na), c(2, 10), tolerance = 1e-12)

  # Regression: all-missing group vector returns nrow x 0 matrix cleanly
  gm_all_na <- MeDuSA:::.fast_group_means(mat_na, c(NA, NA, NA))
  expect_equal(dim(gm_all_na), c(1L, 0L))
  expect_equal(rownames(gm_all_na), "G1")
  expect_equal(length(colnames(gm_all_na)), 0L)
})

test_that("DelayedMatrix counts validate in bounded blocks and normalize lazily", {
  skip_if_not_installed("DelayedArray")
  da_ctor <- getExportedValue("DelayedArray", "DelayedArray")
  cnt <- matrix(c(1, 1, 0, 0, 2, 6), nrow = 2, ncol = 3,
                dimnames = list(c("G1", "G2"), c("C1", "C2", "C3")))
  dm <- da_ctor(cnt)
  expect_true(inherits(dm, "DelayedMatrix"))

  ln_dm <- MeDuSA:::.get_lognorm_matrix(dm, features = factor(c("G2", "G1")))
  expect_true(inherits(ln_dm, "DelayedMatrix"))
  ln_ref <- MeDuSA:::.get_lognorm_matrix(cnt, features = factor(c("G2", "G1")))
  expect_equal(as.matrix(ln_dm), as.matrix(ln_ref), tolerance = 1e-12)

  # Partial final block negative check
  cnt_neg <- cnt; cnt_neg[2, 3] <- -1
  expect_error(MeDuSA:::.validate_and_colsums_counts(da_ctor(cnt_neg), "dm_neg", block_size = 2L), "negative")
})

test_that("Legacy Seurat Assay exact-name contract, factor IDs, and log1p(CP10K) provenance work cleanly", {
  set.seed(2)
  G <- 20; c_n <- 12
  cnt <- matrix(rpois(G * c_n, lambda = 4), nrow = G, ncol = c_n,
                dimnames = list(paste0("G", seq_len(G)), paste0("C", seq_len(c_n))))
  cnt[1, ] <- cnt[1, ] + 500L
  sp_cnt <- Matrix::Matrix(cnt, sparse = TRUE)

  a3 <- SeuratObject::CreateAssayObject(counts = sp_cnt)
  sce3 <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = a3))
  expect_false(inherits(sce3[["RNA"]], "StdAssay"))

  # Regression: legacy lookup MUST NOT partial-match ("co") or read non-expression slots ("key")
  expect_error(MeDuSA:::.get_expr_matrix(sce3, layer = "co"), class = "medusa_layer_missing")
  expect_error(MeDuSA:::.get_expr_matrix(sce3, layer = "key"), class = "medusa_layer_missing")

  # Character and factor IDs on Seurat object
  m3 <- MeDuSA:::.get_expr_matrix(sce3, layer = "counts",
                                  features = factor(c("G5", "G2")),
                                  cells = factor(c("C10", "C3")))
  expect_equal(rownames(m3), c("G5", "G2"))
  expect_equal(colnames(m3), c("C10", "C3"))
  expect_equal(as.matrix(m3), cnt[c("G5", "G2"), c("C10", "C3")])

  # Single-element factor("C3") selects C3 (not C1)
  m3_c3 <- MeDuSA:::.get_expr_matrix(sce3, layer = "counts", cells = factor("C3"))
  expect_equal(colnames(m3_c3), "C3")
  expect_equal(as.matrix(m3_c3), cnt[, "C3", drop = FALSE])

  # Full-library log1p(CP10K) invariance under feature subsetting + factor features
  ln_full <- MeDuSA:::.get_lognorm_matrix(sce3, features = factor(c("G5", "G2")))
  ln_sub  <- MeDuSA:::.get_lognorm_matrix(sce3, features = c("G2", "G5", "G10"))
  expect_equal(rownames(ln_full), c("G5", "G2"))
  expect_equal(as.matrix(ln_full), as.matrix(ln_sub[c("G5", "G2"), , drop = FALSE]), tolerance = 1e-12)

  # Raw integer counts with max <= 30 (where legacy data == counts) + zero-library cell
  cnt_small <- matrix(c(1, 1, 0, 0, 0, 3), nrow = 2, ncol = 3,
                      dimnames = list(c("G1", "G2"), c("C1", "C2", "C3")))
  sce_small <- suppressWarnings(SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(counts = Matrix::Matrix(cnt_small, sparse = TRUE))
  ))
  ln_small <- MeDuSA:::.get_lognorm_matrix(sce_small)
  cs_s <- colSums(cnt_small)
  expected_ln <- log1p(sweep(cnt_small, 2, ifelse(cs_s > 0, 1e4 / cs_s, 0), "*"))
  expect_equal(as.matrix(ln_small), expected_ln, tolerance = 1e-12)

  # Numerical regression: counts (1, 1) normalized with scale.factor = 1000 stores log1p(500),
  # but .get_lognorm_matrix() MUST compute log1p(CP10K) = log1p(5000) from full-library counts
  sce_sf1k <- Seurat::NormalizeData(sce_small, normalization.method = "LogNormalize",
                                    scale.factor = 1000, verbose = FALSE)
  ln_sf1k <- MeDuSA:::.get_lognorm_matrix(sce_sf1k, features = factor(c("G2", "G1")),
                                          cells = factor("C1"))
  expect_equal(rownames(ln_sf1k), c("G2", "G1"))
  expect_equal(colnames(ln_sf1k), "C1")
  expect_equal(as.numeric(ln_sf1k), rep(log1p(5000), 2), tolerance = 1e-12)

  # Regression: stale NormalizeData(scale.factor = 10000) command history MUST NOT certify
  # a data-only assay after data is replaced with raw counts and counts is removed
  sce_stale <- Seurat::NormalizeData(sce_small, normalization.method = "LogNormalize",
                                     scale.factor = 10000, verbose = FALSE)
  sce_stale[["RNA"]]@data <- Matrix::Matrix(cnt_small, sparse = TRUE)
  sce_stale[["RNA"]]@counts <- methods::new("dgCMatrix")
  expect_error(MeDuSA:::.get_lognorm_matrix(sce_stale), "provenance")

  # Regression: layer-attached provenance survives cell subsetting on a data-only assay
  sce_prov <- sce_small
  norm_sp <- Matrix::Matrix(expected_ln, sparse = TRUE)
  attr(norm_sp, "log1p_cp10k") <- TRUE
  sce_prov[["RNA"]]@data <- norm_sp
  sce_prov[["RNA"]]@counts <- methods::new("dgCMatrix")
  ln_prov <- MeDuSA:::.get_lognorm_matrix(sce_prov, features = factor(c("G2", "G1")), cells = factor("C1"))
  expect_equal(rownames(ln_prov), c("G2", "G1"))
  expect_equal(colnames(ln_prov), "C1")
  expect_equal(as.matrix(ln_prov), expected_ln[c("G2", "G1"), "C1", drop = FALSE], tolerance = 1e-12)

  # Data-only assay without layer provenance succeeds ONLY with explicit data_is_log1p_cp10k = TRUE
  sce_noprof <- sce_small
  sce_noprof[["RNA"]]@data <- Matrix::Matrix(expected_ln, sparse = TRUE)
  sce_noprof[["RNA"]]@counts <- methods::new("dgCMatrix")
  expect_error(MeDuSA:::.get_lognorm_matrix(sce_noprof), "provenance")
  ln_opt <- MeDuSA:::.get_lognorm_matrix(sce_noprof, data_is_log1p_cp10k = TRUE)
  expect_equal(as.matrix(ln_opt), expected_ln, tolerance = 1e-12)

  # Non-missing-layer errors MUST propagate (never swallowed as missing counts)
  expect_error(MeDuSA:::.get_lognorm_matrix(sce3, assay = "NO_SUCH_ASSAY"), "not found")
  expect_error(MeDuSA:::.get_lognorm_matrix(sce3, cells = c("C1", "NO_SUCH_CELL")), "missing")
})

test_that("Seurat v5 StdAssay (Assay5 & Assay5T), shared-barcode merge, and split Assay5 MK_gam work cleanly", {
  skip_if_not(exists("CreateAssay5Object", envir = asNamespace("SeuratObject"), inherits = FALSE),
              "SeuratObject Assay5 not available")

  create_a5 <- getExportedValue("SeuratObject", "CreateAssay5Object")
  so_layers <- getExportedValue("SeuratObject", "Layers")
  so_ldata_set <- getExportedValue("SeuratObject", "LayerData<-")

  mA <- Matrix::Matrix(matrix(c(1, 2, 3, 4, 5, 6), nrow = 3, ncol = 2,
                              dimnames = list(c("G1", "G2", "G3"), c("C3", "C1"))), sparse = TRUE)
  mB <- Matrix::Matrix(matrix(c(7, 8, 9, 10, 11, 12), nrow = 3, ncol = 2,
                              dimnames = list(c("G1", "G2", "G3"), c("C4", "C2"))), sparse = TRUE)

  # Explicit Assay5 constructor (independent of Seurat.object.assay.version option)
  a5_split <- create_a5(counts = list(A = mA, B = mB))
  sce5 <- SeuratObject::CreateSeuratObject(counts = a5_split)
  expect_true(inherits(sce5[["RNA"]], "StdAssay"))
  expect_equal(so_layers(sce5[["RNA"]]), c("counts.A", "counts.B"))

  # 1. Split-layer fallback: requesting "data" with fallback_to_counts = TRUE merges counts.A + counts.B
  m_fb <- MeDuSA:::.get_expr_matrix(sce5, layer = "data", fallback_to_counts = TRUE)
  expect_equal(attr(m_fb, "source_layer"), "counts")
  expect_equal(colnames(m_fb), colnames(sce5))
  expect_equal(as.matrix(m_fb), cbind(as.matrix(mA), as.matrix(mB))[, colnames(sce5)])

  # With fallback disabled, missing "data" throws medusa_layer_missing
  expect_error(MeDuSA:::.get_expr_matrix(sce5, layer = "data", fallback_to_counts = FALSE),
               class = "medusa_layer_missing")

  # 2. Custom split-layer family: extracts ONLY custom.A + custom.B (never partial or custom_extra.A)
  sce5[["RNA"]] <- so_ldata_set(sce5[["RNA"]], layer = "custom.A", value = mA * 2)
  sce5[["RNA"]] <- so_ldata_set(sce5[["RNA"]], layer = "custom.B", value = mB * 2)
  sce5[["RNA"]] <- so_ldata_set(sce5[["RNA"]], layer = "custom_extra.A", value = mA * 100)
  m_cust <- MeDuSA:::.get_expr_matrix(sce5, layer = "custom")
  expect_equal(attr(m_cust, "source_layer"), "custom")
  expect_equal(colnames(m_cust), colnames(sce5))
  expect_equal(as.matrix(m_cust), cbind(as.matrix(mA * 2), as.matrix(mB * 2))[, colnames(sce5)])

  # 3. Regression: shared barcode C1 across disjoint-feature split layers ((G1, C1)=1 and (G2, C1)=3)
  # MUST merge into one column C1 with CP10K log1p(c(2500, 7500)) (never C1 / C1.1!)
  s1 <- Matrix::sparseMatrix(i = c(1L, 1L, 2L), j = c(1L, 2L, 2L), x = c(1, 2, 1), dims = c(2L, 2L),
                             dimnames = list(c("G1", "G3"), c("C1", "C2")))
  s2 <- Matrix::sparseMatrix(i = c(1L, 1L, 2L), j = c(1L, 2L, 2L), x = c(3, 4, 1), dims = c(2L, 2L),
                             dimnames = list(c("G2", "G4"), c("C1", "C3")))
  a5_shared <- create_a5(counts = list(A = s1, B = s2))
  sce5_shared <- SeuratObject::CreateSeuratObject(counts = a5_shared)
  m_shared <- MeDuSA:::.get_expr_matrix(sce5_shared, layer = "counts", cells = "C1")
  expect_equal(dim(m_shared), c(4L, 1L))
  expect_equal(colnames(m_shared), "C1")
  expect_equal(as.numeric(m_shared[c("G1", "G2"), "C1"]), c(1, 3), tolerance = 1e-12)
  ln_shared <- MeDuSA:::.get_lognorm_matrix(sce5_shared, cells = "C1")
  expect_equal(dim(ln_shared), c(4L, 1L))
  expect_equal(colnames(ln_shared), "C1")
  expect_equal(as.numeric(ln_shared[c("G1", "G2"), "C1"]), log1p(c(2500, 7500)), tolerance = 1e-12)
  # Feature-subsetted CP10K still uses full-library denominator 1 + 3 = 4
  ln_shared_g1 <- MeDuSA:::.get_lognorm_matrix(sce5_shared, features = c("G1", "G2"), cells = "C1")
  expect_equal(as.numeric(ln_shared_g1), log1p(c(2500, 7500)), tolerance = 1e-12)

  # 4. Regression: overlapping split layers with conflicting values (2 vs 9) MUST error
  d1 <- matrix(c(2, 3, 4, 5), nrow = 2, ncol = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  d2 <- matrix(c(9, 10, 11, 12), nrow = 2, ncol = 2, dimnames = list(c("G1", "G2"), c("C1", "C3")))
  a5_ov <- suppressWarnings(create_a5(counts = list(A = d1, B = d2)))
  sce5_ov <- SeuratObject::CreateSeuratObject(counts = a5_ov)
  expect_error(MeDuSA:::.get_expr_matrix(sce5_ov, layer = "counts"), "overlapping")

  # 5. Regression: transposed v5 Assay5T (inherits StdAssay) extracts named features/cells properly
  if (methods::isClass("Assay5T")) {
    a5_base <- create_a5(counts = mA)
    a5t <- methods::new(
      "Assay5T",
      layers = list(counts = Matrix::t(methods::slot(a5_base, "layers")[["counts"]])),
      cells = methods::slot(a5_base, "cells"),
      features = methods::slot(a5_base, "features"),
      default = methods::slot(a5_base, "default"),
      assay.orig = methods::slot(a5_base, "assay.orig"),
      meta.data = methods::slot(a5_base, "meta.data"),
      misc = methods::slot(a5_base, "misc"),
      key = methods::slot(a5_base, "key")
    )
    sce5t <- SeuratObject::CreateSeuratObject(counts = a5t)
    expect_true(inherits(sce5t[["RNA"]], "Assay5T"))
    m_t <- MeDuSA:::.get_expr_matrix(sce5t, layer = "counts",
                                     features = factor(c("G3", "G1")),
                                     cells = factor(c("C1", "C3")))
    expect_equal(rownames(m_t), c("G3", "G1"))
    expect_equal(colnames(m_t), c("C1", "C3"))
    expect_equal(as.matrix(m_t), as.matrix(mA)[c("G3", "G1"), c("C1", "C3")])
  }

  # 6. Factor cell/feature subsetting on split Assay5 (single-cell request skips non-matching layers)
  m_fac5 <- MeDuSA:::.get_expr_matrix(sce5, layer = "counts",
                                      features = factor(c("G3", "G1")),
                                      cells = factor(c("C2", "C3")))
  expect_equal(rownames(m_fac5), c("G3", "G1"))
  expect_equal(colnames(m_fac5), c("C2", "C3"))
  expected_all <- cbind(as.matrix(mA), as.matrix(mB))
  expect_equal(as.matrix(m_fac5), expected_all[c("G3", "G1"), c("C2", "C3")])

  # 7. Assay5 NormalizeData(scale.factor = 1000) regression test
  cnt_11 <- Matrix::Matrix(matrix(c(1, 1, 2, 0), nrow = 2, ncol = 2,
                                  dimnames = list(c("G1", "G2"), c("C1", "C2"))), sparse = TRUE)
  sce5_11 <- SeuratObject::CreateSeuratObject(counts = create_a5(counts = cnt_11))
  sce5_11 <- Seurat::NormalizeData(sce5_11, normalization.method = "LogNormalize",
                                   scale.factor = 1000, verbose = FALSE)
  ln5_11 <- MeDuSA:::.get_lognorm_matrix(sce5_11, cells = factor("C1"))
  expect_equal(as.numeric(ln5_11), rep(log1p(5000), 2), tolerance = 1e-12)

  # 8. Data-only Assay5 layer provenance survives cell subsetting
  exp_11 <- log1p(sweep(as.matrix(cnt_11), 2, 1e4 / colSums(as.matrix(cnt_11)), "*"))
  a5_data <- create_a5(data = Matrix::Matrix(exp_11, sparse = TRUE))
  attr(a5_data@layers[["data"]], "log1p_cp10k") <- TRUE
  sce5_data <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = a5_data))
  ln5_data <- MeDuSA:::.get_lognorm_matrix(sce5_data, cells = factor("C1"))
  expect_equal(as.matrix(ln5_data), exp_11[, "C1", drop = FALSE], tolerance = 1e-12)

})

test_that("BPCells-backed Assay5 counts validate in bounded blocks and normalize cleanly", {
  skip_if_not_installed("BPCells")
  skip_if_not(exists("CreateAssay5Object", envir = asNamespace("SeuratObject"), inherits = FALSE),
              "SeuratObject Assay5 not available")

  create_a5 <- getExportedValue("SeuratObject", "CreateAssay5Object")
  bp_write  <- getExportedValue("BPCells", "write_matrix_dir")
  bp_open   <- getExportedValue("BPCells", "open_matrix_dir")

  cnt <- matrix(c(1, 1, 0, 0, 2, 6), nrow = 2, ncol = 3,
                dimnames = list(c("G1", "G2"), c("C1", "C2", "C3")))
  sp_cnt <- Matrix::Matrix(cnt, sparse = TRUE)
  td <- tempfile("bpcells_medusa_")
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  bp_write(sp_cnt, dir = td)
  bp_mat <- bp_open(td)

  sce_bp <- SeuratObject::CreateSeuratObject(counts = create_a5(counts = bp_mat))
  ln_bp <- MeDuSA:::.get_lognorm_matrix(sce_bp, features = factor(c("G2", "G1")))
  expect_true(inherits(ln_bp, "IterableMatrix"))
  cs <- colSums(cnt)
  expected <- log1p(sweep(cnt, 2, ifelse(cs > 0, 1e4 / cs, 0), "*"))[c("G2", "G1"), , drop = FALSE]
  expect_equal(as.matrix(ln_bp), expected, tolerance = 1e-6)

  # Verify partial final block (block_size = 2L on 3 columns) catches negative count in column 3
  cnt_neg <- cnt
  cnt_neg[2, 3] <- -1
  td_neg <- tempfile("bpcells_medusa_neg_")
  on.exit(unlink(td_neg, recursive = TRUE), add = TRUE)
  bp_write(Matrix::Matrix(cnt_neg, sparse = TRUE), dir = td_neg)
  bp_neg <- bp_open(td_neg)
  expect_error(MeDuSA:::.validate_and_colsums_counts(bp_neg, "bp_neg", block_size = 2L), "negative")
})

test_that("Plain matrix positional indexing handles duplicate colnames and structured Matrix merges retain counts", {
  # Regression #8: duplicate colnames with numeric/logical positional indexing MUST select column 2 (value 9)
  dup_m <- matrix(c(1, 9), nrow = 1, dimnames = list("G1", c("C", "C")))
  m_pos <- MeDuSA:::.get_expr_matrix(dup_m, cells = 2L)
  expect_equal(as.numeric(m_pos), 9)
  m_log <- MeDuSA:::.get_expr_matrix(dup_m, cells = c(FALSE, TRUE))
  expect_equal(as.numeric(m_log), 9)

  # Regression #3: structured Matrix pieces (Diagonal unit diag & symmetric dsCMatrix) keep nonzeros when merged
  d_unit <- Matrix::Diagonal(2)
  dimnames(d_unit) <- list(c("G1", "G2"), c("C1", "C2"))
  z_col <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                dims = c(2L, 1L), dimnames = list(c("G1", "G2"), "C3"))
  merged_d <- MeDuSA:::.merge_layer_pieces_by_name(
    list(d_unit, z_col), c("G1", "G2"), c("C1", "C2", "C3"), c("G1", "G2"), c("C1", "C2", "C3")
  )
  expect_equal(as.matrix(merged_d),
               matrix(c(1, 0, 0, 1, 0, 0), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2", "C3"))),
               tolerance = 1e-12)
  expect_equal(as.numeric(Matrix::colSums(merged_d)), c(1, 1, 0))

  sym_m <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(1L, 1L), x = c(2, 5), symmetric = TRUE,
                                dims = c(2L, 2L), dimnames = list(c("G1", "G2"), c("G1", "G2")))
  z_col_s <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                  dims = c(2L, 1L), dimnames = list(c("G1", "G2"), "G3"))
  merged_s <- MeDuSA:::.merge_layer_pieces_by_name(
    list(sym_m, z_col_s), c("G1", "G2"), c("G1", "G2", "G3"), c("G1", "G2"), c("G1", "G2", "G3")
  )
  expect_equal(as.matrix(merged_s),
               matrix(c(2, 5, 5, 0, 0, 0), nrow = 2, dimnames = list(c("G1", "G2"), c("G1", "G2", "G3"))),
               tolerance = 1e-12)
})

test_that("DelayedMatrix split merging handles both homogeneous lazy cbind and heterogeneous blockwise merge", {
  skip_if_not_installed("DelayedArray")
  da_ctor <- getExportedValue("DelayedArray", "DelayedArray")

  m1 <- matrix(c(1, 2, 3, 4), nrow = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  m2 <- matrix(c(5, 6, 7, 8), nrow = 2, dimnames = list(c("G1", "G2"), c("C3", "C4")))
  da1 <- da_ctor(m1); da2 <- da_ctor(m2)

  # Homogeneous same-feature disjoint DelayedMatrix pieces stay lazy DelayedMatrix
  comb_da <- MeDuSA:::.merge_layer_pieces_by_name(
    list(da1, da2), c("G1", "G2"), c("C1", "C2", "C3", "C4"), c("G1", "G2"), c("C1", "C2", "C3", "C4")
  )
  expect_true(inherits(comb_da, "DelayedMatrix"))
  expect_equal(as.matrix(comb_da), cbind(m1, m2), tolerance = 1e-12)

  # Partial cell coverage (requested C5 missing from both pieces) must NOT take lazy path without C5
  comb_pad <- MeDuSA:::.merge_layer_pieces_by_name(
    list(da1, da2), c("G1", "G2"), c("C1", "C2", "C3", "C4", "C5"),
    c("G1", "G2"), c("C1", "C2", "C3", "C4", "C5"), block_size = 1L
  )
  expect_equal(colnames(comb_pad), c("C1", "C2", "C3", "C4", "C5"))
  expect_equal(as.numeric(comb_pad[, "C5"]), c(0, 0))
  expect_equal(as.matrix(comb_pad[, 1:4]), cbind(m1, m2), tolerance = 1e-12)

  # .fast_group_means and .materialize_backed_to_dgc work on DelayedMatrix
  gm_da <- MeDuSA:::.fast_group_means(comb_da, c("A", "A", "B", "B"), group_order = c("A", "B"), block_size = 2L)
  expect_equal(gm_da, MeDuSA:::.fast_group_means(cbind(m1, m2), c("A", "A", "B", "B"), group_order = c("A", "B")),
               tolerance = 1e-12)
  dgc_da <- MeDuSA:::.materialize_backed_to_dgc(comb_da, block_size = 2L)
  expect_true(inherits(dgc_da, "CsparseMatrix"))
  expect_equal(as.matrix(dgc_da), cbind(m1, m2), tolerance = 1e-12)
  expect_error(MeDuSA:::.materialize_backed_to_dgc(comb_da, max_entries = 2), "limit")
})

test_that("StdAssay exact layer + suffixed sibling collects both (disjoint) and rejects overlaps", {
  skip_if_not(exists("CreateAssay5Object", envir = asNamespace("SeuratObject"), inherits = FALSE),
              "SeuratObject Assay5 not available")
  create_a5 <- getExportedValue("SeuratObject", "CreateAssay5Object")
  so_ldata_set <- getExportedValue("SeuratObject", "LayerData<-")

  # Disjoint: exact 'counts' (C1, C2) + sibling 'counts.B' (C3, C4) -> MUST return all 4 cells!
  mA <- Matrix::Matrix(matrix(1:4, nrow = 2, ncol = 2, dimnames = list(c("G1", "G2"), c("C1", "C2"))), sparse = TRUE)
  mB <- Matrix::Matrix(matrix(5:8, nrow = 2, ncol = 2, dimnames = list(c("G1", "G2"), c("C3", "C4"))), sparse = TRUE)
  a5_mix <- create_a5(counts = list(A = mA, B = mB))
  # Rename counts.A -> exact counts while keeping counts.B
  names(a5_mix@layers)[names(a5_mix@layers) == "counts.A"] <- "counts"
  colnames(a5_mix@cells)[colnames(a5_mix@cells) == "counts.A"] <- "counts"
  colnames(a5_mix@features)[colnames(a5_mix@features) == "counts.A"] <- "counts"
  sce_mix <- SeuratObject::CreateSeuratObject(counts = a5_mix)

  m_all <- MeDuSA:::.get_expr_matrix(sce_mix, layer = "counts")
  expect_equal(colnames(m_all), c("C1", "C2", "C3", "C4"))
  expect_equal(as.matrix(m_all), cbind(as.matrix(mA), as.matrix(mB)), tolerance = 1e-12)

  # Overlapping: exact 'counts' and sibling 'counts.B' share (G1, C1) -> MUST error
  d1 <- matrix(c(2, 3, 4, 5), nrow = 2, ncol = 2, dimnames = list(c("G1", "G2"), c("C1", "C2")))
  d2 <- matrix(c(9, 10, 11, 12), nrow = 2, ncol = 2, dimnames = list(c("G1", "G2"), c("C1", "C3")))
  a5_ov2 <- suppressWarnings(create_a5(counts = list(A = d1, B = d2)))
  names(a5_ov2@layers)[names(a5_ov2@layers) == "counts.A"] <- "counts"
  colnames(a5_ov2@cells)[colnames(a5_ov2@cells) == "counts.A"] <- "counts"
  colnames(a5_ov2@features)[colnames(a5_ov2@features) == "counts.A"] <- "counts"
  sce_ov2 <- SeuratObject::CreateSeuratObject(counts = a5_ov2)
  expect_error(MeDuSA:::.get_expr_matrix(sce_ov2, layer = "counts"), "overlapping")
})

test_that("BPCells-backed Assay5 works with MK_gam and split lazy cbind", {
  skip_if_not_installed("BPCells")
  skip_if_not(exists("CreateAssay5Object", envir = asNamespace("SeuratObject"), inherits = FALSE),
              "SeuratObject Assay5 not available")
  create_a5 <- getExportedValue("SeuratObject", "CreateAssay5Object")
  bp_write  <- getExportedValue("BPCells", "write_matrix_dir")
  bp_open   <- getExportedValue("BPCells", "open_matrix_dir")

  set.seed(7)
  n_c <- 40
  pt <- seq(0, 1, length.out = n_c)
  c_names <- paste0("Cell", seq_len(n_c))
  g_mat <- rbind(
    `G-up`   = rpois(n_c, lambda = exp(0.5 + 3.0 * pt)),
    `G-down` = rpois(n_c, lambda = exp(3.5 - 3.0 * pt)),
    `G-flat` = rpois(n_c, lambda = 5)
  )
  colnames(g_mat) <- c_names
  td1 <- tempfile("bp_mk1_"); td2 <- tempfile("bp_mk2_")
  on.exit(unlink(c(td1, td2), recursive = TRUE), add = TRUE)
  bp_write(Matrix::Matrix(g_mat[, 1:20], sparse = TRUE), dir = td1)
  bp_write(Matrix::Matrix(g_mat[, 21:40], sparse = TRUE), dir = td2)
  b1 <- bp_open(td1); b2 <- bp_open(td2)

  sce_bp_mk <- SeuratObject::CreateSeuratObject(counts = create_a5(counts = list(A = b1, B = b2)))
  sce_bp_mk$cell_trajectory <- pt
  bins <- ifelse(pt < 0.5, "Bin1", "Bin2")
  names(bins) <- c_names

  # Extracted split BPCells counts stay lazy IterableMatrix
  m_bp <- MeDuSA:::.get_expr_matrix(sce_bp_mk, layer = "counts")
  expect_true(inherits(m_bp, "IterableMatrix"))
  expect_equal(as.matrix(m_bp), g_mat, tolerance = 1e-12)

  # .fast_group_means and .row_nonzero_counts run blockwise on split BPCells Assay5
  gm_bp <- MeDuSA:::.fast_group_means(m_bp, bins, group_order = c("Bin1", "Bin2"), block_size = 16L)
  expect_equal(gm_bp, MeDuSA:::.fast_group_means(g_mat, bins, group_order = c("Bin1", "Bin2")), tolerance = 1e-12)
})
