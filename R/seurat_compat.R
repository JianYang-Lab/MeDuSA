# Seurat v3-v6 and sparse/out-of-core matrix compatibility helpers for MeDuSA v2.0

.stop_layer_missing <- function(msg) {
  stop(structure(list(message = msg, call = NULL),
                 class = c("medusa_layer_missing", "error", "condition")))
}

.has_exact_log1p_attr <- function(x) {
  isTRUE(attr(x, "log1p_cp10k", exact = TRUE))
}

#' @keywords internal
.get_default_assay <- function(sce, assay = NULL) {
  if (!is.null(assay)) return(assay)
  if (inherits(sce, "Seurat")) {
    a <- tryCatch(SeuratObject::DefaultAssay(sce), error = function(e) NULL)
    if (!is.null(a) && nzchar(a)) return(a)
    if ("RNA" %in% names(sce@assays)) return("RNA")
    return(names(sce@assays)[1])
  }
  "RNA"
}

.resolve_count_assay <- function(sce, preferred = NULL) {
  active_a <- .get_default_assay(sce, preferred)
  if (!inherits(sce, "Seurat")) return(active_a)
  has_counts <- function(a) {
    if (!(a %in% names(sce@assays))) return(FALSE)
    assay_obj <- sce[[a]]
    if (inherits(assay_obj, "StdAssay")) {
      so_layers <- getExportedValue("SeuratObject", "Layers")
      lyrs <- so_layers(assay_obj)
      return(("counts" %in% lyrs) || any(startsWith(lyrs, "counts.")))
    }
    if ("counts" %in% methods::slotNames(assay_obj)) {
      return(.is_nonempty_matrix(methods::slot(assay_obj, "counts")))
    }
    FALSE
  }
  if (!is.null(preferred)) return(active_a)
  if ("RNA" %in% names(sce@assays) && has_counts("RNA")) return("RNA")
  if (has_counts(active_a)) return(active_a)
  active_a
}

.resolve_target_features <- function(features, avail_features, label, actual_layer) {
  if (is.null(features)) return(avail_features)
  if (is.factor(features)) features <- as.character(features)
  if (!is.character(features)) {
    stop("'features' must be a character or factor vector of feature names.")
  }
  if (anyNA(features)) {
    stop("'features' must not contain NA values.")
  }
  if (is.null(avail_features)) stop("Expression matrix lacks gene rownames.")
  missing_f <- setdiff(features, avail_features)
  if (length(missing_f) > 0L) {
    stop(sprintf("%d requested features missing from assay '%s' layer '%s'.",
                 length(missing_f), label, actual_layer))
  }
  features
}

.resolve_target_cells <- function(cells, sce, avail_cells, label, actual_layer) {
  if (is.null(cells)) return(avail_cells)
  if (is.factor(cells)) cells <- as.character(cells)
  if (is.character(cells)) {
    if (anyNA(cells)) stop("'cells' must not contain NA values.")
    if (is.null(avail_cells)) stop("Expression matrix lacks cell colnames.")
    missing_c <- setdiff(cells, avail_cells)
    if (length(missing_c) > 0L) {
      stop(sprintf("%d requested cells missing from assay '%s' layer '%s'.",
                   length(missing_c), label, actual_layer))
    }
    return(cells)
  }
  if (is.logical(cells)) {
    if (anyNA(cells)) stop("'cells' must not contain NA values.")
    ref_cells <- if (inherits(sce, "Seurat")) colnames(sce) else avail_cells
    if (length(cells) != length(ref_cells)) {
      stop(sprintf("Logical 'cells' length (%d) does not match number of cells (%d).",
                   length(cells), length(ref_cells)))
    }
    cell_names <- ref_cells[cells]
    missing_c <- setdiff(cell_names, avail_cells)
    if (length(missing_c) > 0L) {
      stop(sprintf("%d indexed cells missing from assay '%s' layer '%s'.",
                   length(missing_c), label, actual_layer))
    }
    return(cell_names)
  }
  if (is.numeric(cells)) {
    if (anyNA(cells) || any(!is.finite(cells))) {
      stop("Numeric 'cells' indices must be finite non-NA integers.")
    }
    if (any(cells != floor(cells))) stop("Numeric 'cells' indices must be integers.")
    ref_cells <- if (inherits(sce, "Seurat")) colnames(sce) else avail_cells
    n_ref <- length(ref_cells)
    if (length(cells) > 0L && (any(cells == 0) || any(abs(cells) > n_ref))) {
      stop("Numeric 'cells' indices out of bounds.")
    }
    idx <- as.integer(cells)
    cell_names <- ref_cells[idx]
    missing_c <- setdiff(cell_names, avail_cells)
    if (length(missing_c) > 0L) {
      stop(sprintf("%d indexed cells missing from assay '%s' layer '%s'.",
                   length(missing_c), label, actual_layer))
    }
    return(cell_names)
  }
  stop("'cells' must be a character, factor, integer, or logical vector.")
}

.subset_features <- function(mat, features, label, actual_layer) {
  if (is.null(features)) return(mat)
  target_f <- .resolve_target_features(features, rownames(mat), label, actual_layer)
  mat[target_f, , drop = FALSE]
}

.subset_cells <- function(mat, cells, sce, label, actual_layer) {
  if (is.null(cells)) return(mat)
  # For plain matrices, apply validated numeric/logical positional indices directly
  # (avoids collapsing duplicate column names via colnames(mat)[idx])
  if (!inherits(sce, "Seurat")) {
    if (is.factor(cells)) cells <- as.character(cells)
    if (is.character(cells)) {
      if (anyNA(cells)) stop("'cells' must not contain NA values.")
      if (is.null(colnames(mat))) stop("Expression matrix lacks cell colnames.")
      missing_c <- setdiff(cells, colnames(mat))
      if (length(missing_c) > 0L) {
        stop(sprintf("%d requested cells missing from assay '%s' layer '%s'.",
                     length(missing_c), label, actual_layer))
      }
      return(mat[, cells, drop = FALSE])
    }
    if (is.logical(cells)) {
      if (anyNA(cells)) stop("'cells' must not contain NA values.")
      if (length(cells) != ncol(mat)) {
        stop(sprintf("Logical 'cells' length (%d) does not match number of cells (%d).",
                     length(cells), ncol(mat)))
      }
      return(mat[, cells, drop = FALSE])
    }
    if (is.numeric(cells)) {
      if (anyNA(cells) || any(!is.finite(cells))) {
        stop("Numeric 'cells' indices must be finite non-NA integers.")
      }
      if (any(cells != floor(cells))) stop("Numeric 'cells' indices must be integers.")
      n_ref <- ncol(mat)
      if (length(cells) > 0L && (any(cells == 0) || any(abs(cells) > n_ref))) {
        stop("Numeric 'cells' indices out of bounds.")
      }
      return(mat[, as.integer(cells), drop = FALSE])
    }
    stop("'cells' must be a character, factor, integer, or logical vector.")
  }
  target_c <- .resolve_target_cells(cells, sce, colnames(mat), label, actual_layer)
  mat[, target_c, drop = FALSE]
}

.is_nonempty_matrix <- function(x) {
  d <- dim(x)
  !is.null(x) && !is.null(d) && length(d) == 2L && d[1L] > 0L && d[2L] > 0L
}

.check_split_layer_overlaps <- function(cm, fm, pref_matches, assay) {
  k <- length(pref_matches)
  if (k <= 1L) return(invisible(NULL))
  for (ii in seq_len(k - 1L)) {
    for (jj in seq.int(ii + 1L, k)) {
      if (any(cm[, ii] & cm[, jj]) && any(fm[, ii] & fm[, jj])) {
        stop(sprintf(
          "Split layers '%s' and '%s' in assay '%s' have overlapping (feature, cell) coordinates; resolve or join them explicitly.",
          pref_matches[ii], pref_matches[jj], assay
        ))
      }
    }
  }
  invisible(NULL)
}

.extract_piece_triplets <- function(pk, row_map, col_map, block_size = 2048L) {
  if (inherits(pk, "IterableMatrix")) {
    nc <- ncol(pk)
    if (nc == 0L || nrow(pk) == 0L) return(list(i = integer(0), j = integer(0), x = numeric(0)))
    bi <- list(); bj <- list(); bx <- list()
    idx <- 0L
    for (start in seq.int(1L, nc, by = block_size)) {
      end <- min(nc, start + block_size - 1L)
      blk_t <- methods::as(methods::as(pk[, start:end, drop = FALSE], "dgCMatrix"), "TsparseMatrix")
      if (length(blk_t@i) > 0L) {
        idx <- idx + 1L
        bi[[idx]] <- row_map[blk_t@i + 1L]
        bj[[idx]] <- col_map[start - 1L + blk_t@j + 1L]
        bx[[idx]] <- as.numeric(blk_t@x)
      }
    }
    return(list(i = unlist(bi, use.names = FALSE),
                j = unlist(bj, use.names = FALSE),
                x = unlist(bx, use.names = FALSE)))
  }
  if (inherits(pk, "DelayedMatrix")) {
    nc <- ncol(pk)
    if (nc == 0L || nrow(pk) == 0L) return(list(i = integer(0), j = integer(0), x = numeric(0)))
    bi <- list(); bj <- list(); bx <- list()
    idx <- 0L
    for (start in seq.int(1L, nc, by = block_size)) {
      end <- min(nc, start + block_size - 1L)
      blk_m <- as.matrix(pk[, start:end, drop = FALSE])
      blk_sp <- methods::as(Matrix::Matrix(blk_m, sparse = TRUE), "generalMatrix")
      blk_t <- methods::as(blk_sp, "TsparseMatrix")
      if (length(blk_t@i) > 0L) {
        idx <- idx + 1L
        bi[[idx]] <- row_map[blk_t@i + 1L]
        bj[[idx]] <- col_map[start - 1L + blk_t@j + 1L]
        bx[[idx]] <- if (inherits(blk_t, "nMatrix")) rep(1.0, length(blk_t@i)) else as.numeric(blk_t@x)
      }
    }
    return(list(i = unlist(bi, use.names = FALSE),
                j = unlist(bj, use.names = FALSE),
                x = unlist(bx, use.names = FALSE)))
  }
  if (inherits(pk, "Matrix")) {
    # Coerce structured Matrix subclasses (ddiMatrix, dsCMatrix, dtCMatrix, nsCMatrix, ...)
    # to generalMatrix BEFORE TsparseMatrix so implicit unit diagonals & mirrored triangles are retained!
    pk_gen <- methods::as(pk, "generalMatrix")
    pk_t <- methods::as(pk_gen, "TsparseMatrix")
    if (length(pk_t@i) == 0L) return(list(i = integer(0), j = integer(0), x = numeric(0)))
    x_val <- if (inherits(pk_t, "nMatrix")) rep(1.0, length(pk_t@i)) else as.numeric(pk_t@x)
    return(list(i = row_map[pk_t@i + 1L], j = col_map[pk_t@j + 1L], x = x_val))
  }
  pk_sp <- methods::as(Matrix::Matrix(pk, sparse = TRUE), "generalMatrix")
  pk_t <- methods::as(pk_sp, "TsparseMatrix")
  if (length(pk_t@i) == 0L) return(list(i = integer(0), j = integer(0), x = numeric(0)))
  x_val <- if (inherits(pk_t, "nMatrix")) rep(1.0, length(pk_t@i)) else as.numeric(pk_t@x)
  list(i = row_map[pk_t@i + 1L], j = col_map[pk_t@j + 1L], x = x_val)
}

.merge_layer_pieces_by_name <- function(pieces, uniq_feats, uniq_cells, target_features, target_cells,
                                        block_size = 2048L) {
  n_f <- length(uniq_feats)
  n_c <- length(uniq_cells)
  if (length(pieces) == 0L || n_f == 0L || n_c == 0L) {
    return(Matrix::sparseMatrix(
      i = integer(0), j = integer(0), x = numeric(0),
      dims = c(length(target_features), length(target_cells)),
      dimnames = list(target_features, target_cells)
    ))
  }
  if (length(pieces) == 1L) {
    p1 <- pieces[[1L]]
    if (setequal(rownames(p1), uniq_feats) && setequal(colnames(p1), uniq_cells)) {
      if (!identical(rownames(p1), target_features) || !identical(colnames(p1), target_cells)) {
        return(p1[target_features, target_cells, drop = FALSE])
      }
      return(p1)
    }
  }

  # Lazy fast path when all pieces are out-of-core (IterableMatrix or DelayedMatrix),
  # share disjoint barcodes covering ALL uniq_cells, and have the full uniq_feats set
  all_same_feats <- all(vapply(pieces, function(p) setequal(rownames(p), uniq_feats), logical(1)))
  all_col_names <- unlist(lapply(pieces, colnames), use.names = FALSE)
  disjoint_complete_cells <- !anyDuplicated(all_col_names) && setequal(all_col_names, uniq_cells)
  if (all_same_feats && disjoint_complete_cells) {
    all_bp <- all(vapply(pieces, inherits, logical(1), "IterableMatrix"))
    all_da <- all(vapply(pieces, inherits, logical(1), "DelayedMatrix"))
    if (all_bp || all_da) {
      aligned <- lapply(pieces, function(p) {
        if (identical(rownames(p), uniq_feats)) p else p[uniq_feats, , drop = FALSE]
      })
      comb <- if (all_da) {
        da_cbind <- getExportedValue("DelayedArray", "cbind")
        do.call(da_cbind, aligned)
      } else {
        Reduce(methods::cbind2, aligned)
      }
      if (!identical(rownames(comb), target_features) || !identical(colnames(comb), target_cells)) {
        comb <- comb[target_features, target_cells, drop = FALSE]
      }
      return(comb)
    }
  }

  # General coordinate merge by (feature_name, cell_name):
  # Supports shared barcodes with disjoint features, structured Matrix classes, and bounded-block out-of-core pieces
  i_list <- vector("list", length(pieces))
  j_list <- vector("list", length(pieces))
  x_list <- vector("list", length(pieces))
  for (k in seq_along(pieces)) {
    pk <- pieces[[k]]
    row_map <- match(rownames(pk), uniq_feats)
    col_map <- match(colnames(pk), uniq_cells)
    tr <- .extract_piece_triplets(pk, row_map, col_map, block_size = block_size)
    if (length(tr$i) > 0L) {
      i_list[[k]] <- tr$i
      j_list[[k]] <- tr$j
      x_list[[k]] <- tr$x
    }
  }
  all_i <- unlist(i_list, use.names = FALSE)
  all_j <- unlist(j_list, use.names = FALSE)
  all_x <- unlist(x_list, use.names = FALSE)
  if (length(all_i) == 0L) {
    mat <- Matrix::sparseMatrix(
      i = integer(0), j = integer(0), x = numeric(0),
      dims = c(n_f, n_c), dimnames = list(uniq_feats, uniq_cells)
    )
  } else {
    mat <- Matrix::sparseMatrix(
      i = all_i, j = all_j, x = all_x,
      dims = c(n_f, n_c), dimnames = list(uniq_feats, uniq_cells)
    )
  }
  if (!identical(uniq_feats, target_features) || !identical(uniq_cells, target_cells)) {
    mat <- mat[target_features, target_cells, drop = FALSE]
  }
  mat
}

.extract_stdassay_layers <- function(assay_obj, sce, selected_layers, cand, features, cells, assay) {
  so_ldata <- getExportedValue("SeuratObject", "LayerData")
  cell_logmap <- methods::slot(assay_obj, "cells")
  feat_logmap <- methods::slot(assay_obj, "features")
  all_cells <- rownames(cell_logmap)
  all_feats <- rownames(feat_logmap)
  cm <- cell_logmap[, selected_layers, drop = FALSE]
  fm <- feat_logmap[, selected_layers, drop = FALSE]

  if (length(selected_layers) > 1L) {
    .check_split_layer_overlaps(cm, fm, selected_layers, assay)
  }

  union_cell_mask <- Reduce(`|`, lapply(seq_along(selected_layers), function(k) cm[, k]))
  union_feat_mask <- Reduce(`|`, lapply(seq_along(selected_layers), function(k) fm[, k]))
  avail_cells <- all_cells[union_cell_mask]
  avail_feats <- all_feats[union_feat_mask]
  if (length(avail_cells) == 0L || length(avail_feats) == 0L) {
    .stop_layer_missing(sprintf("Layer '%s' in assay '%s' is empty.", cand, assay))
  }

  target_features <- .resolve_target_features(features, avail_feats, assay, cand)
  target_cells <- .resolve_target_cells(cells, sce, avail_cells, assay, cand)
  uniq_feats <- unique(target_features)
  uniq_cells <- unique(target_cells)

  layer_list <- tryCatch(methods::slot(assay_obj, "layers"), error = function(e) NULL)
  pieces <- list()
  piece_prov <- logical(0)
  for (k in seq_along(selected_layers)) {
    lyr <- selected_layers[k]
    lyr_cells <- all_cells[cm[, k]]
    lyr_feats <- all_feats[fm[, k]]
    sub_cells <- intersect(uniq_cells, lyr_cells)
    sub_feats <- intersect(uniq_feats, lyr_feats)
    if (length(sub_cells) == 0L || length(sub_feats) == 0L) next
    if (inherits(assay_obj, "Assay5T") && is.list(layer_list) && (lyr %in% names(layer_list))) {
      # Bypass SeuratObject:::.GetLayerData2() square-matrix dimnames swap bug on Assay5T
      raw_lyr <- layer_list[[lyr]]
      c_idx <- match(sub_cells, lyr_cells)
      f_idx <- match(sub_feats, lyr_feats)
      sub_raw <- raw_lyr[c_idx, f_idx, drop = FALSE]
      piece <- if (inherits(sub_raw, "Matrix")) Matrix::t(sub_raw) else t(sub_raw)
      dimnames(piece) <- list(sub_feats, sub_cells)
    } else {
      piece <- so_ldata(assay_obj, layer = lyr, features = sub_feats, cells = sub_cells)
    }
    lyr_raw_prov <- is.list(layer_list) && (lyr %in% names(layer_list)) &&
      .has_exact_log1p_attr(layer_list[[lyr]])
    pieces[[length(pieces) + 1L]] <- piece
    piece_prov <- c(piece_prov, lyr_raw_prov || .has_exact_log1p_attr(piece))
  }

  raw_prov <- length(piece_prov) > 0L && all(piece_prov)
  mat <- .merge_layer_pieces_by_name(pieces, uniq_feats, uniq_cells, target_features, target_cells)
  list(mat = mat, raw_prov = raw_prov)
}

#' Extract raw assay layer matrix with explicit provenance (Seurat v3-v6)
#' Always subsets by validated feature/cell names (never positional indices across layers).
#' On StdAssay (Assay5 & Assay5T), collects both exact layer and suffixed siblings, resolves
#' requested cells/features BEFORE extracting from matching layers, and merges by (feature, cell) name.
#' @keywords internal
.get_expr_matrix <- function(sce, layer = "counts", assay = NULL, features = NULL, cells = NULL,
                             fallback_to_counts = TRUE) {
  actual_layer <- layer
  assay_label <- "matrix"
  raw_prov <- FALSE
  if (!inherits(sce, "Seurat")) {
    mat <- sce
    raw_prov <- .has_exact_log1p_attr(mat)
    mat <- .subset_features(mat, features, assay_label, actual_layer)
    mat <- .subset_cells(mat, cells, sce, assay_label, actual_layer)
  } else {
    assay <- .get_default_assay(sce, assay)
    assay_label <- assay
    if (!(assay %in% names(sce@assays))) {
      stop(sprintf("Assay '%s' not found in Seurat object. Available assays: %s",
                   assay, paste(names(sce@assays), collapse = ", ")))
    }
    assay_obj <- sce[[assay]]
    if (inherits(assay_obj, "StdAssay")) {
      # Resolve SeuratObject v5 exports dynamically so R CMD check stays clean on SeuratObject v4
      so_layers <- getExportedValue("SeuratObject", "Layers")
      avail_layers <- so_layers(assay_obj)
      candidates <- layer
      if (isTRUE(fallback_to_counts) && identical(layer, "data")) {
        candidates <- c(candidates, "counts")
      }
      selected_layers <- NULL
      for (cand in candidates) {
        exact_match <- if (cand %in% avail_layers) cand else character(0)
        pref_matches <- avail_layers[startsWith(avail_layers, paste0(cand, "."))]
        cand_layers <- c(exact_match, pref_matches)
        if (length(cand_layers) > 0L) {
          actual_layer <- cand
          selected_layers <- cand_layers
          break
        }
      }
      if (is.null(selected_layers)) {
        .stop_layer_missing(sprintf(
          "Layer '%s' not found in assay '%s'. Available layers: %s",
          layer, assay, paste(avail_layers, collapse = ", ")
        ))
      }
      extracted <- .extract_stdassay_layers(assay_obj, sce, selected_layers, actual_layer,
                                            features, cells, assay)
      mat <- extracted$mat
      raw_prov <- extracted$raw_prov
    } else {
      # Legacy Seurat Assay: restrict strictly to exact expression slots (never partial-match)
      valid_legacy_slots <- c("counts", "data", "scale.data")
      extract_legacy <- function(slot_name) {
        if (!(slot_name %in% valid_legacy_slots)) return(NULL)
        if (!(slot_name %in% methods::slotNames(assay_obj))) return(NULL)
        methods::slot(assay_obj, slot_name)
      }
      mat <- extract_legacy(layer)
      if (!.is_nonempty_matrix(mat) && isTRUE(fallback_to_counts) && identical(layer, "data")) {
        actual_layer <- "counts"
        mat <- extract_legacy("counts")
      }
      if (!.is_nonempty_matrix(mat)) {
        .stop_layer_missing(sprintf("Layer/slot '%s' not found or empty in assay '%s'.", layer, assay))
      }
      raw_prov <- .has_exact_log1p_attr(mat)
      mat <- .subset_features(mat, features, assay_label, actual_layer)
      mat <- .subset_cells(mat, cells, sce, assay_label, actual_layer)
    }
  }

  attr(mat, "source_layer") <- actual_layer
  if (raw_prov) attr(mat, "log1p_cp10k") <- TRUE
  mat
}

.row_nonzero_counts <- function(mat, block_size = 2048L) {
  nr <- nrow(mat)
  nc <- ncol(mat)
  nnz <- numeric(nr)
  names(nnz) <- rownames(mat)
  if (nr == 0L || nc == 0L) return(nnz)
  if (inherits(mat, "IterableMatrix")) {
    for (start in seq.int(1L, nc, by = block_size)) {
      end <- min(nc, start + block_size - 1L)
      blk <- methods::as(mat[, start:end, drop = FALSE], "dgCMatrix")
      nnz <- nnz + as.numeric(Matrix::rowSums(blk > 0))
    }
    return(nnz)
  }
  if (inherits(mat, "DelayedMatrix")) {
    for (start in seq.int(1L, nc, by = block_size)) {
      end <- min(nc, start + block_size - 1L)
      blk <- as.matrix(mat[, start:end, drop = FALSE])
      nnz <- nnz + as.numeric(rowSums(blk > 0))
    }
    return(nnz)
  }
  as.numeric(Matrix::rowSums(mat > 0))
}

.materialize_backed_to_dgc <- function(mat, max_entries = 1e8, block_size = 2048L) {
  if (!inherits(mat, "IterableMatrix") && !inherits(mat, "DelayedMatrix")) {
    return(mat)
  }
  nr <- nrow(mat); nc <- ncol(mat)
  if (as.double(nr) * as.double(nc) > max_entries) {
    stop(sprintf(
      "Matrix (%d x %d) exceeds in-memory conversion limit (%.0f entries); subset genes or cells before running tradeSeq.",
      nr, nc, max_entries
    ))
  }
  if (nc == 0L || nr == 0L) {
    return(Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                dims = c(nr, nc), dimnames = dimnames(mat)))
  }
  blocks <- list()
  idx <- 0L
  for (start in seq.int(1L, nc, by = block_size)) {
    end <- min(nc, start + block_size - 1L)
    idx <- idx + 1L
    if (inherits(mat, "IterableMatrix")) {
      blocks[[idx]] <- methods::as(mat[, start:end, drop = FALSE], "dgCMatrix")
    } else {
      blk <- Matrix::Matrix(as.matrix(mat[, start:end, drop = FALSE]), sparse = TRUE)
      blocks[[idx]] <- methods::as(methods::as(blk, "generalMatrix"), "CsparseMatrix")
    }
  }
  out <- do.call(cbind, blocks)
  dimnames(out) <- dimnames(mat)
  out
}

#' Fast sparse-native group mean computation (replaces Seurat::AverageExpression)
#' Computes arithmetic group means directly on the supplied matrix scale (unlike
#' Seurat::AverageExpression(layer = "data"), which back-transforms via expm1() first).
#' Supports in-memory dense/sparse matrices and bounded-block IterableMatrix / DelayedMatrix.
#' @keywords internal
.fast_group_means <- function(mat, groups, group_order = NULL, block_size = 2048L) {
  groups <- as.character(groups)
  if (length(groups) != ncol(mat)) {
    stop("Length of 'groups' must match ncol(mat).")
  }
  valid_groups <- unique(groups[!is.na(groups)])
  if (is.null(group_order)) {
    group_order <- valid_groups
  } else {
    group_order <- unique(as.character(group_order))
    group_order <- group_order[!is.na(group_order)]
    group_order <- intersect(group_order, valid_groups)
  }
  g_fac <- factor(groups, levels = group_order)
  lvls <- levels(g_fac)
  keep <- !is.na(g_fac)
  if (length(lvls) == 0L || !any(keep)) {
    return(matrix(numeric(0), nrow = nrow(mat), ncol = 0L,
                  dimnames = list(rownames(mat), character(0))))
  }
  if (!all(keep)) {
    mat <- mat[, keep, drop = FALSE]
    g_fac <- g_fac[keep]
  }
  counts <- tabulate(g_fac, nbins = length(lvls))
  ind <- Matrix::sparseMatrix(
    i = seq_along(g_fac),
    j = as.integer(g_fac),
    x = 1.0 / counts[as.integer(g_fac)],
    dims = c(length(g_fac), length(lvls))
  )
  if (inherits(mat, "IterableMatrix") || inherits(mat, "DelayedMatrix")) {
    nc <- ncol(mat)
    res <- matrix(0.0, nrow = nrow(mat), ncol = length(lvls),
                  dimnames = list(rownames(mat), lvls))
    for (start in seq.int(1L, nc, by = block_size)) {
      end <- min(nc, start + block_size - 1L)
      blk <- if (inherits(mat, "IterableMatrix")) {
        methods::as(mat[, start:end, drop = FALSE], "dgCMatrix")
      } else {
        as.matrix(mat[, start:end, drop = FALSE])
      }
      res <- res + as.matrix(blk %*% ind[start:end, , drop = FALSE])
    }
    return(res)
  }
  res <- as.matrix(mat %*% ind)
  rownames(res) <- rownames(mat)
  colnames(res) <- lvls
  res
}

.validate_and_colsums_counts <- function(mat, label, block_size = 2048L) {
  if (inherits(mat, "IterableMatrix")) {
    nc <- ncol(mat)
    cs <- numeric(nc)
    if (nc > 0L) {
      for (start in seq.int(1L, nc, by = block_size)) {
        end <- min(nc, start + block_size - 1L)
        blk <- methods::as(mat[, start:end, drop = FALSE], "dgCMatrix")
        x <- methods::slot(blk, "x")
        if (length(x) > 0L && (any(!is.finite(x)) || any(x < 0))) {
          stop(sprintf("Counts matrix in '%s' contains negative or non-finite values.", label))
        }
        cs[start:end] <- as.numeric(Matrix::colSums(blk))
      }
    }
  } else if (inherits(mat, "DelayedMatrix")) {
    nc <- ncol(mat)
    cs <- numeric(nc)
    if (nc > 0L) {
      for (start in seq.int(1L, nc, by = block_size)) {
        end <- min(nc, start + block_size - 1L)
        blk <- as.matrix(mat[, start:end, drop = FALSE])
        if (!is.numeric(blk) && !is.logical(blk)) {
          stop(sprintf("Counts matrix in '%s' must be numeric or logical.", label))
        }
        if (length(blk) > 0L && (any(!is.finite(blk)) || any(blk < 0))) {
          stop(sprintf("Counts matrix in '%s' contains negative or non-finite values.", label))
        }
        cs[start:end] <- as.numeric(colSums(blk))
      }
    }
  } else if (inherits(mat, "nMatrix")) {
    cs <- as.numeric(Matrix::colSums(mat))
  } else if (inherits(mat, "lMatrix")) {
    x <- methods::slot(mat, "x")
    if (length(x) > 0L && anyNA(x)) {
      stop(sprintf("Counts matrix in '%s' contains NA values.", label))
    }
    cs <- as.numeric(Matrix::colSums(mat))
  } else if (inherits(mat, "Matrix")) {
    if ("x" %in% methods::slotNames(mat)) {
      x <- methods::slot(mat, "x")
      if (length(x) > 0L && (any(!is.finite(x)) || any(x < 0))) {
        stop(sprintf("Counts matrix in '%s' contains negative or non-finite values.", label))
      }
    }
    cs <- as.numeric(Matrix::colSums(mat))
  } else {
    if (!is.numeric(mat) && !is.logical(mat)) {
      stop(sprintf("Counts matrix in '%s' must be numeric or logical.", label))
    }
    if (length(mat) > 0L && (any(!is.finite(mat)) || any(mat < 0))) {
      stop(sprintf("Counts matrix in '%s' contains negative or non-finite values.", label))
    }
    cs <- as.numeric(colSums(mat))
  }
  if (any(!is.finite(cs)) || any(cs < 0)) {
    stop(sprintf("Counts matrix in '%s' has non-finite or negative library totals.", label))
  }
  cs
}

.normalize_counts_to_log1p_cp10k <- function(mat_full, features, label, layer_name) {
  cs <- .validate_and_colsums_counts(mat_full, label)
  sf <- ifelse(cs > 0, 1e4 / cs, 0)
  if (any(!is.finite(sf))) {
    stop(sprintf("Counts matrix in '%s' produced non-finite scaling factors.", label))
  }
  base_sub <- .subset_features(mat_full, features, label, layer_name)
  if (inherits(base_sub, "IterableMatrix")) {
    bp_mul <- getExportedValue("BPCells", "multiply_cols")
    out <- log1p(bp_mul(base_sub, sf))
    attr(out, "log1p_cp10k") <- TRUE
    return(out)
  }
  if (inherits(base_sub, "DelayedMatrix")) {
    out <- log1p(t(t(base_sub) * sf))
    attr(out, "log1p_cp10k") <- TRUE
    return(out)
  }
  norm_mat <- base_sub %*% Matrix::Diagonal(x = sf)
  colnames(norm_mat) <- colnames(base_sub)
  rownames(norm_mat) <- rownames(base_sub)
  out <- log1p(norm_mat)
  attr(out, "log1p_cp10k") <- TRUE
  out
}

#' Ensure a full-library log1p(CP10K) matrix for marker testing without mutating user object
#' Always computes from full-library counts whenever available so scale.factor != 10000 or
#' alternative normalizations in the data layer can never silently return the wrong scale.
#' For data-only inputs without counts, requires explicit layer-attached log1p_cp10k provenance
#' (checked before subsetting with exact attribute matching) or data_is_log1p_cp10k = TRUE,
#' and propagates non-missing-layer errors.
#' @keywords internal
.get_lognorm_matrix <- function(sce, assay = NULL, features = NULL, cells = NULL,
                                data_is_log1p_cp10k = FALSE) {
  if (!inherits(sce, "Seurat")) {
    mat_full <- .get_expr_matrix(sce, features = NULL, cells = cells)
    if (isTRUE(data_is_log1p_cp10k) || .has_exact_log1p_attr(mat_full)) {
      out <- .subset_features(mat_full, features, "matrix", "data")
      attr(out, "log1p_cp10k") <- TRUE
      return(out)
    }
    return(.normalize_counts_to_log1p_cp10k(mat_full, features, "matrix", "counts"))
  }

  assay <- .get_default_assay(sce, assay)
  # Probe counts first; catch ONLY absent counts layer so assay/cell/object errors propagate!
  mat_cnt_full <- tryCatch(
    .get_expr_matrix(sce, layer = "counts", assay = assay, features = NULL, cells = cells,
                     fallback_to_counts = FALSE),
    medusa_layer_missing = function(e) NULL
  )

  if (!is.null(mat_cnt_full)) {
    return(.normalize_counts_to_log1p_cp10k(mat_cnt_full, features, assay, "counts"))
  }

  # Counts absent: accept data ONLY with explicit layer-attached provenance or caller opt-in
  mat_data_full <- .get_expr_matrix(sce, layer = "data", assay = assay, features = NULL, cells = cells,
                                    fallback_to_counts = FALSE)
  if (!isTRUE(data_is_log1p_cp10k) && !.has_exact_log1p_attr(mat_data_full)) {
    stop(sprintf(
      paste0("Counts layer not found in assay '%s', and the 'data' layer lacks verified ",
             "log1p(CP10K) provenance. Provide raw counts, attach attr(layer, 'log1p_cp10k') <- TRUE ",
             "to the normalized layer, or pass data_is_log1p_cp10k = TRUE."),
      assay
    ))
  }
  out <- .subset_features(mat_data_full, features, assay, "data")
  attr(out, "log1p_cp10k") <- TRUE
  out
}
