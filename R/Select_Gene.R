################################################################################
## Marker Gene Selection for MeDuSA v2.0
################################################################################

#' Partition a 1D cell trajectory into cell-state bins
#' @param XY Numeric vector of trajectory / pseudotime values.
#' @param nbins Integer number of bins.
#' @return Character vector of bin labels (\code{"bin1"}, ..., \code{"binK"}).
#' @export
Partition_cell_trajectory <- function(XY, nbins) {
  XY <- as.numeric(XY)
  nbins <- max(1L, as.integer(nbins))
  if (nbins == 1L || length(unique(XY)) <= 1L) {
    return(rep("bin1", length(XY)))
  }
  cellLocation <- cut(XY, breaks = nbins, labels = FALSE, include.lowest = TRUE)
  paste0("bin", cellLocation)
}

#' Align user-supplied coordinate matrix safely to focal cells
#' @keywords internal
.align_focal_coords <- function(coords, sce, focal_cells) {
  cm <- as.matrix(coords)
  if (!is.numeric(cm)) stop("'coords' must be a numeric matrix.")
  if (any(!is.finite(cm))) stop("'coords' contains non-finite values.")
  n_focal <- length(focal_cells)
  if (!is.null(rownames(cm))) {
    if (any(duplicated(rownames(cm)))) stop("'coords' contains duplicate rownames.")
    if (!all(focal_cells %in% rownames(cm))) {
      stop("Named 'coords' is missing focal cell IDs (refusing unsafe positional fallback).")
    }
    return(cm[focal_cells, , drop = FALSE])
  }
  if (nrow(cm) == n_focal) {
    rownames(cm) <- focal_cells
    return(cm)
  }
  if (nrow(cm) == ncol(sce)) {
    idx <- match(focal_cells, colnames(sce))
    cm <- cm[idx, , drop = FALSE]
    rownames(cm) <- focal_cells
    return(cm)
  }
  stop("'coords' row count must match focal cells or total cells in 'sce'.")
}

.resolve_ncpu <- function(ncpu, upper = Inf) {
  dc <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (is.na(dc) || !is.finite(dc) || dc < 1L) dc <- 1L
  req <- suppressWarnings(as.integer(ncpu))
  if (length(req) != 1L || is.na(req) || req < 1L) req <- 1L
  max(1L, min(req, as.integer(dc), as.integer(upper)))
}

#' Select trajectory- or manifold-informative marker genes
#'
#' @param sce A \code{Seurat} object containing the focal cell type.
#' @param bulk Bulk RNA-seq matrix (genes x samples).
#' @param geneNumber Target number of marker genes (default 200).
#' @param nbins Number of bins/partitions along the trajectory or manifold (default 10).
#' @param family Distribution family for GAM / tradeSeq (default \code{"gaussian"}).
#' @param k Basis dimension / spline knots for spline / GAM / tradeSeq (default 10).
#' @param ncpu Number of CPU cores (default 1).
#' @param method Gene selection method: \code{"wilcox"}, \code{"gam"} (penalized
#'   \code{mgcv::gam} smooth-term test with BH FDR), \code{"spline"} (fast fixed
#'   natural cubic spline F-test with BH FDR), or \code{"tradeSeq"}.
#' @param assay Assay name in \code{sce} (default NULL prefers \code{"RNA"} when it contains counts, otherwise \code{DefaultAssay(sce)}).
#' @param layer Expression layer supplying raw counts for marker selection (default \code{"counts"}).
#' @param coords Optional multi-dimensional coordinate matrix (cells x d).
#' @param stateCol Optional metadata column of pre-defined cell states.
#' @param seed Random seed for coordinate clustering (locally scoped).
#' @return Character vector of selected marker genes.
#' @export
MeDuSA_marker <- function(sce, bulk, geneNumber = 200, nbins = 10, family = "gaussian",
                          k = 10, ncpu = 1, method = "wilcox",
                          assay = NULL, layer = "counts",
                          coords = NULL, stateCol = NULL, seed = 42L) {
  assay_use <- if (is.null(assay)) .resolve_count_assay(sce) else assay
  assay_mat <- .get_expr_matrix(sce, layer = layer, assay = assay_use)
  avail_genes <- rownames(assay_mat)
  avail_cells <- intersect(colnames(sce), colnames(assay_mat))
  if (length(avail_cells) < 4L) {
    stop("Fewer than 4 focal cells available in the selected assay/layer.")
  }

  # Resolve 1D trajectory independently of stateCol (supports stateCol + 1-col coords)
  resolved_traj <- NULL
  coords_mat <- NULL
  if (!is.null(coords)) {
    coords_mat <- .align_focal_coords(coords, sce, avail_cells)
    if (ncol(coords_mat) == 1L) {
      resolved_traj <- as.numeric(coords_mat[, 1])
    }
  } else if ("cell_trajectory" %in% colnames(sce@meta.data)) {
    traj_col <- sce@meta.data[avail_cells, "cell_trajectory"]
    if (is.factor(traj_col)) stop("'cell_trajectory' must be numeric, not a factor.")
    resolved_traj <- as.numeric(traj_col)
    if (any(!is.finite(resolved_traj))) stop("Non-finite values in 'cell_trajectory'.")
  }

  if (!is.null(stateCol)) {
    if (!(stateCol %in% colnames(sce@meta.data))) {
      stop(sprintf("Specified stateCol '%s' not found in sce@meta.data.", stateCol))
    }
    cellStateBin <- as.character(sce@meta.data[avail_cells, stateCol])
    if (any(is.na(cellStateBin))) stop("NA values found in 'stateCol'.")
  } else if (!is.null(coords_mat)) {
    if (ncol(coords_mat) == 1L) {
      cellStateBin <- Partition_cell_trajectory(resolved_traj, nbins)
    } else {
      sds_c <- apply(coords_mat, 2, stats::sd)
      keep_ax <- is.finite(sds_c) & (sds_c > 1e-12)
      if (!any(keep_ax)) stop("All coordinate axes have zero variance.")
      cm_sc <- scale(coords_mat[, keep_ax, drop = FALSE])
      n_uniq <- nrow(unique(cm_sc))
      n_cl <- min(as.integer(nbins), max(2L, floor(length(avail_cells) / 10L)), n_uniq)
      if (n_cl < 2L) stop("Too few distinct spatial coordinates for marker clustering.")
      has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit({
        if (has_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
      }, add = TRUE)
      set.seed(seed)
      km <- stats::kmeans(cm_sc, centers = n_cl, iter.max = 50, nstart = 5)
      cellStateBin <- paste0("bin", km$cluster)
    }
  } else {
    check_metadata(sce@meta.data, "cell_trajectory")
    cellStateBin <- Partition_cell_trajectory(resolved_traj, nbins)
  }

  commonGene <- intersect(avail_genes, rownames(bulk))
  if (length(commonGene) == 0L) {
    stop("No common genes found between selected assay in 'sce' and 'bulk'.")
  }

  method <- match.arg(method, choices = c("wilcox", "gam", "spline", "tradeSeq"))
  merged_bins <- cellStateBin

  if (method == "wilcox") {
    w_res <- MK_wilcox(sce, commonGene = commonGene, cellStateBin = cellStateBin,
                       ncpu = ncpu, geneNumber = geneNumber, assay = assay_use,
                       layer = layer, cells = avail_cells, traj = resolved_traj)
    mk_list <- w_res$mk
    merged_bins <- w_res$cellStateBin
  } else if (method %in% c("gam", "spline")) {
    if (is.null(resolved_traj)) {
      warning(sprintf("'%s' marker selection requires a 1D trajectory; falling back to 'wilcox'.", method))
      w_res <- MK_wilcox(sce, commonGene = commonGene, cellStateBin = cellStateBin,
                         ncpu = ncpu, geneNumber = geneNumber, assay = assay_use,
                         layer = layer, cells = avail_cells, traj = NULL)
      mk_list <- w_res$mk
      merged_bins <- w_res$cellStateBin
    } else {
      mk_list <- MK_gam(sce, commonGene = commonGene, cellStateBin = cellStateBin,
                        ncpu = ncpu, family = family, k = k, geneNumber = geneNumber,
                        assay = assay_use, layer = layer, cells = avail_cells,
                        traj = resolved_traj, force_spline = (method == "spline"))
    }
  } else {
    if (is.null(resolved_traj)) {
      stop("'tradeSeq' marker selection requires a 1D trajectory.")
    }
    mk_list <- MK_tradeSeq(sce, commonGene = commonGene, cellStateBin = cellStateBin,
                           family = family, k = k, geneNumber = geneNumber,
                           assay = assay_use, layer = layer, cells = avail_cells,
                           traj = resolved_traj)
  }

  MK_balance(sce, bulk, mk_list, cellStateBin = merged_bins,
             assay = assay_use, layer = layer, cells = avail_cells)
}

#' Wilcoxon rank-sum marker selection
#' @keywords internal
MK_wilcox <- function(sce, commonGene, cellStateBin, ncpu = 1, geneNumber = 200,
                      assay = NULL, layer = "counts", cells = NULL, traj = NULL) {
  assay <- if (is.null(assay)) .resolve_count_assay(sce) else assay
  if (is.null(cells)) cells <- colnames(sce)
  cellStateBin <- as.character(cellStateBin)

  # Merge tiny bins (<= 20 cells) with nearest large bin if 1D trajectory available
  tab <- table(cellStateBin)
  smallBin <- names(which(tab <= 20))
  largeBin <- names(which(tab > 20))
  if (length(smallBin) > 0L && length(largeBin) >= 2L && !is.null(traj) && length(traj) == length(cellStateBin)) {
    st <- stats::aggregate(traj, by = list(cellStateBin), FUN = stats::median)
    sv <- stats::setNames(st[, 2], st[, 1])
    for (bin in smallBin) {
      mergeBin <- largeBin[which.min(abs(sv[largeBin] - sv[[bin]]))]
      cellStateBin[cellStateBin == bin] <- mergeBin
    }
  }

  binName <- names(which(table(cellStateBin) > 3))
  binNum <- length(binName)
  if (binNum < 2L) {
    stop("Fewer than 2 valid cell-state bins (>3 cells) for marker selection.")
  }
  GeneNumberBin <- max(1L, round(geneNumber / binNum))

  # Compute full-library log1p(CP10K) on the selected layer/assay before feature subsetting
  if (identical(layer, "counts")) {
    log_mat <- .get_lognorm_matrix(sce, assay = assay, features = commonGene, cells = cells)
  } else {
    cnt_full <- .get_expr_matrix(sce, layer = layer, assay = assay, features = NULL, cells = cells,
                                 fallback_to_counts = FALSE)
    log_mat <- .normalize_counts_to_log1p_cp10k(cnt_full, commonGene, assay, layer)
  }
  log_mat_mem <- .materialize_backed_to_dgc(log_mat)
  log_mat_sp <- if (inherits(log_mat_mem, "CsparseMatrix")) log_mat_mem else Matrix::Matrix(log_mat_mem, sparse = TRUE)
  sce_tmp <- suppressWarnings(Seurat::CreateSeuratObject(counts = log_mat_sp))
  if (inherits(sce_tmp[["RNA"]], "StdAssay")) {
    so_ldata_set <- getExportedValue("SeuratObject", "LayerData<-")
    sce_tmp[["RNA"]] <- so_ldata_set(sce_tmp[["RNA"]], layer = "data", value = log_mat_sp)
  } else {
    sce_tmp[["RNA"]]@data <- log_mat_sp
  }
  Seurat::Idents(sce_tmp) <- factor(cellStateBin)

  ncpu_use <- .resolve_ncpu(ncpu, upper = binNum)
  message(sprintf("Selecting marker genes using Wilcoxon test (%d bins, %d cores).", binNum, ncpu_use))

  find_one_bin <- function(focalBin) {
    mk_tab <- tryCatch(
      suppressWarnings(Seurat::FindMarkers(
        sce_tmp, ident.1 = focalBin, only.pos = TRUE,
        min.pct = 0.1, logfc.threshold = 0.25,
        mean.fxn = function(x) log2(1 + Matrix::rowMeans(expm1(x))),
        verbose = FALSE
      )),
      error = function(e) {
        if (grepl("No features pass", conditionMessage(e), ignore.case = TRUE)) return(NULL)
        stop(sprintf("FindMarkers failed for bin '%s': %s", focalBin, conditionMessage(e)))
      }
    )
    if (is.null(mk_tab) || nrow(mk_tab) == 0L) return(character(0))
    mk_tab <- mk_tab[!is.na(mk_tab$p_val_adj) & mk_tab$p_val_adj < 0.01, , drop = FALSE]
    if (nrow(mk_tab) == 0L) return(character(0))
    lfc_col <- intersect(c("avg_log2FC", "avg_logFC"), colnames(mk_tab))[1]
    if (!is.na(lfc_col)) {
      mk_tab <- mk_tab[order(mk_tab[[lfc_col]], decreasing = TRUE), , drop = FALSE]
    }
    rownames(mk_tab)
  }

  if (ncpu_use > 1L && .Platform$OS.type == "unix") {
    mk_all <- parallel::mclapply(binName, find_one_bin, mc.cores = ncpu_use)
  } else {
    mk_all <- lapply(binName, find_one_bin)
  }
  names(mk_all) <- binName

  all_cand <- unique(unlist(mk_all))
  if (length(all_cand) == 0L) {
    stop("No significant marker genes found (p_val_adj < 0.01). Try providing 'markerGene' manually.")
  }

  expMean <- .fast_group_means(log_mat[all_cand, , drop = FALSE], cellStateBin, group_order = binName)
  maxBin_idx <- max.col(expMean, ties.method = "first")
  peak_bin <- stats::setNames(colnames(expMean)[maxBin_idx], rownames(expMean))

  mk_out <- lapply(binName, function(focalBin) {
    cand <- mk_all[[focalBin]]
    if (length(cand) == 0L) return(character(0))
    peak_specific <- cand[peak_bin[cand] == focalBin]
    if (length(peak_specific) >= GeneNumberBin) {
      utils::head(peak_specific, GeneNumberBin)
    } else if (length(peak_specific) > 0L) {
      extras <- setdiff(cand, peak_specific)
      utils::head(c(peak_specific, extras), GeneNumberBin)
    } else {
      utils::head(cand, GeneNumberBin)
    }
  })
  names(mk_out) <- binName
  list(mk = mk_out, cellStateBin = cellStateBin)
}

#' Spline / GAM marker selection
#' @keywords internal
MK_gam <- function(sce, commonGene, cellStateBin, ncpu = 1, family = "gaussian",
                   k = 10, geneNumber = 200, assay = NULL, layer = "counts",
                   cells = NULL, traj = NULL, force_spline = FALSE) {
  assay <- if (is.null(assay)) .resolve_count_assay(sce) else assay
  if (is.null(cells)) cells <- colnames(sce)
  # Extract full count layer once for accurate full-library totals (exposure offset / CP10K)
  cnt_full <- .get_expr_matrix(sce, layer = layer, assay = assay, features = NULL, cells = cells)
  cnt_mat <- cnt_full[commonGene, , drop = FALSE]
  det_rate <- .row_nonzero_counts(cnt_mat) / ncol(cnt_mat)
  eligibleGene <- rownames(cnt_mat)[det_rate > 0.1]
  if (length(eligibleGene) < 10L) {
    eligibleGene <- rownames(cnt_mat)[det_rate > 0.02]
  }
  if (length(eligibleGene) == 0L) {
    stop("No eligible expressed marker genes found.")
  }

  space <- if (!is.null(traj)) as.numeric(traj) else as.numeric(sce@meta.data[cells, "cell_trajectory"])
  n_cells <- length(space)
  n_uniq_t <- length(unique(space))
  if (n_uniq_t < 3L) {
    stop("At least 3 distinct trajectory values are required for spline/GAM marker selection.")
  }

  if (isTRUE(force_spline)) {
    # Fast fixed natural cubic spline F-test (bounded gene blocks avoid huge dense allocations)
    exprsData <- if (identical(layer, "counts")) {
      .get_lognorm_matrix(sce, assay = assay, features = eligibleGene, cells = cells)
    } else {
      .normalize_counts_to_log1p_cp10k(cnt_full, eligibleGene, assay, layer)
    }
    max_df <- min(as.integer(k) - 1L, n_uniq_t - 1L, n_cells - 2L)
    if (max_df >= 2L) {
      n_int <- max_df - 1L
      int_knots <- if (n_int > 0L) {
        qs <- unique(stats::quantile(space, probs = seq_len(n_int) / (n_int + 1L), names = FALSE))
        qs <- qs[qs > min(space) & qs < max(space)]
        if (length(qs) < n_int) {
          u_int <- sort(unique(space))
          u_int <- u_int[u_int > min(space) & u_int < max(space)]
          if (length(u_int) <= n_int) {
            qs <- u_int
          } else {
            idx_k <- unique(round(seq(1, length(u_int), length.out = n_int + 2L)[-c(1L, n_int + 2L)]))
            qs <- u_int[idx_k]
          }
        }
        qs
      } else {
        numeric(0)
      }
      B <- cbind(1.0, splines::ns(space, knots = int_knots, Boundary.knots = range(space)))
    } else {
      B <- cbind(1.0, space - mean(space))
    }
    qrB <- qr(B, tol = 1e-10)
    r_eff <- qrB$rank
    if (r_eff <= 1L || n_cells <= r_eff) {
      stop("Insufficient trajectory variation or cell count for spline F-test.")
    }
    Q <- qr.Q(qrB)[, seq_len(r_eff), drop = FALSE]
    df1 <- r_eff - 1L
    df2 <- n_cells - r_eff

    n_g <- length(eligibleGene)
    F_stat <- numeric(n_g)
    pvals <- numeric(n_g)
    chunk_size <- 512L
    for (st in seq.int(1L, n_g, by = chunk_size)) {
      en <- min(n_g, st + chunk_size - 1L)
      Y_blk <- as.matrix(exprsData[st:en, , drop = FALSE])
      Y_c <- Y_blk - rowMeans(Y_blk)
      tss <- rowSums(Y_c^2)
      YQ <- Y_blk %*% Q
      resid_blk <- Y_blk - tcrossprod(YQ, Q)
      rss <- rowSums(resid_blk^2)
      ess <- pmax(tss - rss, 0.0)
      rss_ok <- (tss > 1e-12) & (rss > 1e-14 * tss)
      f_blk <- ifelse(rss_ok, (ess / df1) / (rss / df2), ifelse(tss > 1e-12 & ess > 0, Inf, 0.0))
      p_blk <- ifelse(is.finite(f_blk), stats::pf(f_blk, df1 = df1, df2 = df2, lower.tail = FALSE), 0.0)
      F_stat[st:en] <- f_blk
      pvals[st:en] <- p_blk
    }
    res_mat <- cbind(stat = F_stat, pval = pvals)
    rownames(res_mat) <- eligibleGene
  } else {
    # Penalized mgcv::gam path: build a fresh family per fit attempt (prevents shared mutable nb() theta state)
    make_gam_family <- function() {
      if (inherits(family, "family")) {
        if (inherits(family, "extended.family") && grepl("negative binomial", tolower(family$family))) {
          th_init <- tryCatch(family$getTheta(), error = function(e) NULL)
          if (!is.null(th_init) && isTRUE(family$fixed)) {
            return(mgcv::nb(theta = th_init, link = family$link))
          }
          return(mgcv::nb(link = family$link))
        }
        return(family)
      }
      if (is.character(family) && length(family) == 1L) {
        f_trim <- trimws(family)
        if (tolower(f_trim) %in% c("nb", "nb()", "negbin", "negbin()")) return(mgcv::nb())
        if (grepl("\\(", f_trim)) {
          env_f <- new.env(parent = asNamespace("stats"))
          env_f$nb <- mgcv::nb
          return(eval(parse(text = f_trim), envir = env_f))
        }
        return(get(f_trim, envir = asNamespace("stats"), mode = "function")())
      }
      if (is.function(family)) return(family())
      family
    }
    fam_probe <- make_gam_family()
    fam_name <- if (inherits(fam_probe, "family")) tolower(fam_probe$family) else tolower(as.character(fam_probe))
    is_count_fam <- grepl("poisson|nb|negbin|negative binomial|quasipoisson", fam_name)
    if (is_count_fam && inherits(fam_probe, "family") && !identical(tolower(fam_probe$link), "log")) {
      stop("Count-family GAM marker selection requires a log link for the library-size exposure offset.")
    }
    log_offset <- NULL
    if (is_count_fam) {
      lib_full <- .validate_and_colsums_counts(cnt_full, assay)
      log_offset <- log(pmax(lib_full, 1.0))
      exprsData <- cnt_mat[eligibleGene, , drop = FALSE]
    } else if (identical(layer, "counts")) {
      exprsData <- .get_lognorm_matrix(sce, assay = assay, features = eligibleGene, cells = cells)
    } else {
      exprsData <- .normalize_counts_to_log1p_cp10k(cnt_full, eligibleGene, assay, layer)
    }

    ncpu_use <- .resolve_ncpu(ncpu, upper = length(eligibleGene))
    k_use <- min(as.integer(k), n_uniq_t - 1L)
    message(sprintf("Selecting marker genes using GAM test (%d genes, family='%s', %d cores).",
                    length(eligibleGene), fam_name, ncpu_use))

    fit_one_gene <- function(i) {
      s <- mgcv::s
      offset <- stats::offset
      y_g <- as.numeric(as.matrix(exprsData[i, , drop = FALSE]))
      df_g <- if (is.null(log_offset)) {
        data.frame(y_g = y_g, space = space)
      } else {
        data.frame(y_g = y_g, space = space, off = log_offset)
      }
      form_cr <- if (is.null(log_offset)) {
        y_g ~ 1 + s(space, k = k_use, bs = "cr", fx = FALSE)
      } else {
        y_g ~ 1 + s(space, k = k_use, bs = "cr", fx = FALSE) + offset(off)
      }
      form_ps <- if (is.null(log_offset)) {
        y_g ~ 1 + s(space, k = k_use, bs = "ps", fx = FALSE)
      } else {
        y_g ~ 1 + s(space, k = k_use, bs = "ps", fx = FALSE) + offset(off)
      }
      gam_mod <- tryCatch(
        mgcv::gam(form_cr, data = df_g, family = make_gam_family(), method = "GCV.Cp"),
        error = function(e) {
          tryCatch(
            mgcv::gam(form_ps, data = df_g, family = make_gam_family(), method = "GCV.Cp"),
            error = function(e2) NULL
          )
        }
      )
      if (is.null(gam_mod)) return(c(stat = NA_real_, pval = NA_real_))
      sm <- summary(gam_mod)
      stat_val <- if (!is.null(sm$chi.sq) && length(sm$chi.sq) >= 1L) unname(sm$chi.sq[1L]) else unname(sm$s.table[1L, 3L])
      c(stat = stat_val, pval = unname(sm$s.pv[1L]))
    }

    if (ncpu_use > 1L && .Platform$OS.type == "unix") {
      res_list <- parallel::mclapply(seq_len(nrow(exprsData)), fit_one_gene, mc.cores = ncpu_use)
    } else {
      res_list <- lapply(seq_len(nrow(exprsData)), fit_one_gene)
    }
    res_mat <- do.call(rbind, res_list)
    rownames(res_mat) <- eligibleGene
  }

  P_adj <- stats::p.adjust(res_mat[, "pval"], method = "BH")
  peak_mat <- if (identical(layer, "counts")) {
    .get_lognorm_matrix(sce, assay = assay, features = eligibleGene, cells = cells)
  } else {
    .normalize_counts_to_log1p_cp10k(cnt_full, eligibleGene, assay, layer)
  }
  expMean <- .fast_group_means(peak_mat, cellStateBin)
  maxBin <- colnames(expMean)[max.col(expMean, ties.method = "first")]
  maxValue <- apply(expMean, 1, max)

  Info <- data.frame(
    bin = maxBin,
    stat = res_mat[, "stat"],
    p_val_adj = P_adj,
    avg_exp = maxValue,
    stringsAsFactors = FALSE
  )
  rownames(Info) <- eligibleGene
  Info <- Info[!is.na(Info$p_val_adj) & Info$p_val_adj < 0.01, , drop = FALSE]

  u_bins <- unique(cellStateBin)
  GeneNumberBin <- max(1L, round(geneNumber / length(u_bins)))
  mk <- lapply(u_bins, function(focalBin) {
    Info_focal <- Info[Info$bin == focalBin, , drop = FALSE]
    if (nrow(Info_focal) == 0L) return(character(0))
    Info_focal <- Info_focal[order(Info_focal$stat, decreasing = TRUE), , drop = FALSE]
    utils::head(rownames(Info_focal), GeneNumberBin)
  })
  names(mk) <- u_bins
  mk
}

#' tradeSeq marker selection (BH FDR, full-library offset, Seurat v5/v6)
#' @keywords internal
MK_tradeSeq <- function(sce, commonGene, cellStateBin, family = "nb", k = 10,
                        geneNumber = 200, assay = NULL, layer = "counts",
                        cells = NULL, traj = NULL) {
  if (!requireNamespace("tradeSeq", quietly = TRUE)) {
    stop("Package 'tradeSeq' is required for method = 'tradeSeq'. Install via BiocManager::install('tradeSeq').")
  }
  assay <- if (is.null(assay)) .resolve_count_assay(sce) else assay
  if (is.null(cells)) cells <- colnames(sce)
  # Compute full-library offset / normalization BEFORE subsetting to commonGene
  cnt_full <- .get_expr_matrix(sce, layer = layer, assay = assay, features = NULL, cells = cells)
  lib_full <- .validate_and_colsums_counts(cnt_full, assay)
  cnt_mat <- cnt_full[commonGene, , drop = FALSE]
  eligibleGene <- rownames(cnt_mat)[(.row_nonzero_counts(cnt_mat) / ncol(cnt_mat)) > 0.1]
  if (length(eligibleGene) == 0L) {
    stop("No eligible expressed marker genes found for tradeSeq.")
  }
  fam_name <- if (inherits(family, "family")) tolower(family$family) else tolower(as.character(family))
  is_count_fam <- grepl("poisson|nb|negbin|negative binomial|quasipoisson", fam_name)
  lognorm_elig <- if (identical(layer, "counts")) {
    .get_lognorm_matrix(sce, assay = assay, features = eligibleGene, cells = cells)
  } else {
    .normalize_counts_to_log1p_cp10k(cnt_full, eligibleGene, assay, layer)
  }
  if (is_count_fam) {
    exprsData <- .materialize_backed_to_dgc(cnt_mat[eligibleGene, , drop = FALSE])
    ts_offset <- log(pmax(lib_full, 1.0))
  } else {
    exprsData <- .materialize_backed_to_dgc(lognorm_elig)
    ts_offset <- rep(0.0, length(lib_full))
  }
  space <- if (!is.null(traj)) as.numeric(traj) else as.numeric(sce@meta.data[cells, "cell_trajectory"])

  message(sprintf("Selecting marker genes using tradeSeq (%d genes, family='%s').",
                  length(eligibleGene), fam_name))
  tradeSeq_obj <- tradeSeq::fitGAM(
    counts = exprsData, pseudotime = space,
    cellWeights = rep(1, length(space)), nknots = k,
    offset = ts_offset, family = family, verbose = FALSE
  )
  Stat <- tradeSeq::associationTest(tradeSeq_obj)
  Chi <- Stat[, "waldStat"]
  P_adj <- stats::p.adjust(Stat[, "pvalue"], method = "BH")
  names(P_adj) <- names(Chi) <- rownames(Stat)

  expMean <- .fast_group_means(lognorm_elig[rownames(Stat), , drop = FALSE], cellStateBin)
  maxBin <- colnames(expMean)[max.col(expMean, ties.method = "first")]
  Info <- data.frame(bin = maxBin, chi = Chi, p_val_adj = P_adj, stringsAsFactors = FALSE)
  rownames(Info) <- rownames(Stat)
  Info <- Info[!is.na(Info$p_val_adj) & Info$p_val_adj < 0.01, , drop = FALSE]

  u_bins <- unique(cellStateBin)
  GeneNumberBin <- max(1L, round(geneNumber / length(u_bins)))
  mk <- lapply(u_bins, function(focalBin) {
    Info_focal <- Info[Info$bin == focalBin, , drop = FALSE]
    if (nrow(Info_focal) == 0L) return(character(0))
    Info_focal <- Info_focal[order(Info_focal$chi, decreasing = TRUE), , drop = FALSE]
    utils::head(rownames(Info_focal), GeneNumberBin)
  })
  names(mk) <- u_bins
  mk
}

#' Balance selected markers across bins and filter extreme expression outliers
#' @keywords internal
MK_balance <- function(sce, bulk, mk, cellStateBin, assay = NULL, layer = "counts", cells = NULL) {
  assay <- if (is.null(assay)) .resolve_count_assay(sce) else assay
  if (is.null(cells)) cells <- colnames(sce)
  mk_all <- unique(unlist(mk))
  if (length(mk_all) == 0L) {
    stop("No significant marker genes passed selection.")
  }

  ref_mat <- .get_expr_matrix(sce, layer = layer, assay = assay, features = mk_all, cells = cells)
  expMean <- .fast_group_means(ref_mat, cellStateBin)
  ref_max <- apply(expMean, 1, max)
  bulk_max <- apply(bulk[mk_all, , drop = FALSE], 1, max)
  keep_g <- mk_all[ref_max <= stats::quantile(ref_max, 0.99, na.rm = TRUE) &
                     bulk_max <= stats::quantile(bulk_max, 0.99, na.rm = TRUE)]
  if (length(keep_g) < 10L) keep_g <- mk_all

  mk_clean <- lapply(mk, function(v) intersect(v, keep_g))
  non_empty <- lengths(mk_clean) > 0L
  if (!any(non_empty)) return(keep_g)
  quota <- max(1L, round(mean(lengths(mk_clean[non_empty])) * 1.5))
  unique(unlist(lapply(mk_clean, function(v) utils::head(v, quota))))
}
