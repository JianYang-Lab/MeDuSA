################################################################################
## Base functions and S4 class definition for MeDuSA v2.0
################################################################################

#' The MeDuSA_Object S4 Class
#'
#' Stores deconvolution estimates, raw plug-in and/or propagated standard errors,
#' reference profiles, trajectory/manifold coordinates, model diagnostics, and
#' variance-explained test results.
#'
#' @slot Estimation A list containing \code{cell_state_abundance},
#'   \code{cell_state_se}, \code{raw_abundance}, \code{raw_se},
#'   \code{TimeBin}, \code{StateCoords}, \code{markerGene}, and \code{ModelInfo}.
#' @slot ExpProfile_cell Reference expression matrix of focal cells (genes x cells).
#' @slot ExpProfile_bulk Bulk RNA-seq expression matrix of marker genes (genes x samples).
#' @slot covariates Full-rank fixed covariate matrix (genes x covariates).
#' @slot VarianceExplain A list containing standardized unweighted reference PVE,
#'   exact finite-sample RLRT, asymptotic LRT, and approximate Wald results from
#'   \code{\link{MeDuSA_VarExplain}}.
#' @exportClass MeDuSA_Object
setClass("MeDuSA_Object",
         representation(
           Estimation = "list",
           ExpProfile_cell = "matrix",
           ExpProfile_bulk = "matrix",
           covariates = "matrix",
           VarianceExplain = "list"
         )
)

#' @keywords internal
Make_MeDuSA_Object <- function(abundance = NULL,
                               TimeBin = NULL,
                               markerGene = NULL,
                               ExpCell = NULL,
                               ExpBulk = NULL,
                               covariates = NULL,
                               abundance_se = NULL,
                               raw_abundance = NULL,
                               raw_se = NULL,
                               StateCoords = NULL,
                               ModelInfo = NULL,
                               VarExplain = NULL,
                               Chi_VarExplain = NULL,
                               Pval_VarExplain = NULL,
                               LRT_VarExplain = NULL,
                               Pval_LRT = NULL) {
  methods::new(
    "MeDuSA_Object",
    Estimation = list(
      cell_state_abundance = abundance,
      cell_state_se = abundance_se,
      raw_abundance = raw_abundance,
      raw_se = raw_se,
      TimeBin = TimeBin,
      StateCoords = StateCoords,
      markerGene = markerGene,
      ModelInfo = ModelInfo
    ),
    ExpProfile_cell = if (is.null(ExpCell)) matrix(numeric(0), 0, 0) else as.matrix(ExpCell),
    ExpProfile_bulk = if (is.null(ExpBulk)) matrix(numeric(0), 0, 0) else as.matrix(ExpBulk),
    covariates = if (is.null(covariates)) matrix(numeric(0), 0, 0) else as.matrix(covariates),
    VarianceExplain = list(
      VarExplain = VarExplain,
      Chi_VarExplain = Chi_VarExplain,
      Pval_VarExplain = Pval_VarExplain,
      LRT_VarExplain = LRT_VarExplain,
      Pval_LRT = Pval_LRT
    )
  )
}

#' @keywords internal
check_metadata <- function(metadata, column) {
  if (!(column %in% colnames(metadata))) {
    stop(paste0("Missing '", column, "' column in @meta.data."))
  }
}

#' Reduce a fixed-effect design matrix to an exact full-rank subset via pivoted QR
#' @keywords internal
reduce_full_rank_X <- function(X, tol = 1e-10) {
  X <- as.matrix(X)
  if (ncol(X) <= 1L) return(X)
  if (any(!is.finite(X))) {
    stop("Fixed-effect covariate matrix contains non-finite values.")
  }
  # Column-equilibrated pivoted QR so covariate measurement units never alter rank
  col_norms <- sqrt(colSums(X^2))
  X_eq <- X
  nz <- col_norms > 0.0
  if (any(nz)) X_eq[, nz] <- sweep(X[, nz, drop = FALSE], 2, col_norms[nz], "/")
  qr_x <- qr(X_eq, tol = tol)
  r <- qr_x$rank
  if (r <= 0L) {
    stop("Fixed-effect covariate matrix has zero numerical rank.")
  }
  keep_idx <- sort(qr_x$pivot[seq_len(r)])
  X[, keep_idx, drop = FALSE]
}

#' @keywords internal
prepare_fixCov <- function(sce, markerGene, fixCov, adj, focal_cells,
                           assay = NULL, layer = "counts", avail_cells = NULL) {
  G <- length(markerGene)
  if (isTRUE(adj)) {
    if (is.null(fixCov)) {
      all_cells <- if (!is.null(avail_cells)) avail_cells else colnames(sce)
      other_cells <- setdiff(all_cells, focal_cells)
      if (length(other_cells) > 0L) {
        other_mat <- .get_expr_matrix(sce, layer = layer, assay = assay,
                                      features = markerGene, cells = other_cells)
        other_ct <- as.character(sce@meta.data[colnames(other_mat), "cell_type"])
        cov_mat <- .fast_group_means(other_mat, other_ct)
        fixCov <- cbind(Intercept = 1, cov_mat)
      } else {
        fixCov <- matrix(1, nrow = G, ncol = 1, dimnames = list(markerGene, "Intercept"))
      }
    } else {
      fixCov <- as.matrix(fixCov)
      if (is.null(rownames(fixCov))) {
        stop("User-supplied 'fixCov' must have gene rownames.")
      }
      missing_g <- setdiff(markerGene, rownames(fixCov))
      if (length(missing_g) > 0L) {
        stop("User-supplied 'fixCov' is missing marker genes.")
      }
      sub_cov <- fixCov[markerGene, , drop = FALSE]
      if (any(!is.finite(sub_cov))) {
        stop("User-supplied 'fixCov' contains non-finite (NA/NaN/Inf) values.")
      }
      fixCov <- cbind(Intercept = 1, sub_cov)
    }
  } else {
    fixCov <- matrix(1, nrow = G, ncol = 1, dimnames = list(markerGene, "Intercept"))
  }

  fixCov <- as.matrix(fixCov)
  rownames(fixCov) <- markerGene
  if (any(!is.finite(fixCov))) {
    stop("Fixed-effect covariate matrix contains non-finite values.")
  }
  if (ncol(fixCov) > 1L) {
    keep_cols <- c(TRUE, apply(fixCov[, -1, drop = FALSE], 2, function(col) {
      stats::sd(col) > 0.0
    }))
    fixCov <- fixCov[, keep_cols, drop = FALSE]
  }
  reduce_full_rank_X(fixCov)
}

#' Validate user-supplied state distance matrix
#' @keywords internal
validate_dist_matrix <- function(distMatrix, state_names) {
  D <- as.matrix(distMatrix)
  if (nrow(D) != ncol(D)) {
    stop("'distMatrix' must be a square matrix.")
  }
  if (xor(is.null(rownames(D)), is.null(colnames(D)))) {
    stop("'distMatrix' must have both rownames and colnames, or neither.")
  }
  if (is.null(rownames(D)) && is.null(colnames(D))) {
    if (nrow(D) != length(state_names)) {
      stop("Unnamed 'distMatrix' dimensions must match the number of states.")
    }
    rownames(D) <- colnames(D) <- state_names
  } else {
    missing_st <- setdiff(state_names, rownames(D))
    if (length(missing_st) > 0L || !all(state_names %in% colnames(D))) {
      stop("'distMatrix' row/colnames must contain all focal state names.")
    }
    D <- D[state_names, state_names, drop = FALSE]
  }
  if (any(!is.finite(D))) {
    stop("'distMatrix' contains non-finite (NA/Inf) entries.")
  }
  if (any(D < -1e-12)) {
    stop("'distMatrix' contains negative distances.")
  }
  if (max(abs(D - t(D))) > 1e-6 * max(D, 1.0)) {
    stop("'distMatrix' must be symmetric.")
  }
  if (max(abs(diag(D))) > 1e-8 * max(D, 1.0)) {
    stop("'distMatrix' must have zero diagonal.")
  }
  D <- 0.5 * (D + t(D))
  diag(D) <- 0
  pmax(D, 0)
}

#' Compute geodesic (kNN shortest-path) or Euclidean distance matrix between states
#' Excludes self from kNN neighbors, tracks connected components,
#' and warns when the kNN graph is disconnected.
#' @keywords internal
compute_state_distances <- function(state_coords, metric = c("euclidean", "geodesic"), k_nn = 6) {
  metric <- match.arg(metric)
  M <- nrow(state_coords)
  D_euc <- as.matrix(stats::dist(state_coords))
  if (metric == "euclidean" || M <= 3L) {
    attr(D_euc, "n_components") <- 1L
    attr(D_euc, "components") <- rep(1L, M)
    return(D_euc)
  }

  k_use <- min(max(2L, as.integer(k_nn)), M - 1L)
  D_graph <- matrix(Inf, M, M)
  diag(D_graph) <- 0
  for (i in seq_len(M)) {
    # Exclude self before selecting k nearest neighbors
    others <- setdiff(seq_len(M), i)
    nbrs <- others[order(D_euc[i, others], others)[seq_len(k_use)]]
    D_graph[i, nbrs] <- D_euc[i, nbrs]
    D_graph[nbrs, i] <- D_euc[nbrs, i]
  }
  # Floyd-Warshall shortest paths (M typically 20-200)
  for (k in seq_len(M)) {
    through_k <- outer(D_graph[, k], D_graph[k, ], "+")
    D_graph <- pmin(D_graph, through_k)
  }

  # Identify connected components explicitly
  comp <- integer(M)
  cid <- 0L
  for (i in seq_len(M)) {
    if (comp[i] == 0L) {
      cid <- cid + 1L
      comp[is.finite(D_graph[i, ])] <- cid
    }
  }

  disc <- !is.finite(D_graph)
  if (any(disc)) {
    warning(sprintf(
      "Geodesic kNN graph (k=%d) has %d disconnected components; bridging with minimum Euclidean inter-component MST edges.",
      k_use, cid
    ))
    # Bridge components via minimum-spanning Euclidean edges between components (true metric!)
    while (length(unique(comp)) > 1L) {
      c1 <- unique(comp)[1]
      in_c1 <- which(comp == c1)
      out_c1 <- which(comp != c1)
      sub_d <- D_euc[in_c1, out_c1, drop = FALSE]
      best_pos <- which(sub_d == min(sub_d), arr.ind = TRUE)[1, ]
      u <- in_c1[best_pos[1]]
      v <- out_c1[best_pos[2]]
      D_graph[u, v] <- D_graph[v, u] <- D_euc[u, v]
      c_merge <- comp[v]
      comp[comp == c_merge] <- c1
    }
    # Recompute exact shortest paths on bridged connected graph
    for (k in seq_len(M)) {
      through_k <- outer(D_graph[, k], D_graph[k, ], "+")
      D_graph <- pmin(D_graph, through_k)
    }
  }

  D_graph <- 0.5 * (D_graph + t(D_graph))
  diag(D_graph) <- 0
  attr(D_graph, "n_components") <- cid
  attr(D_graph, "components") <- comp
  D_graph
}

#' Prepare focal cell matrices for 1D trajectories, multi-D coords, or stateCol-only mode
#' Supports named alignment, 1-state and constant-axis handling, and locally scoped RNG.
#' @keywords internal
prepare_focal <- function(sce, resolution, markerGene, focal_cells,
                          assay = NULL, layer = "counts",
                          coords = NULL, stateCol = NULL, distMatrix = NULL,
                          distMetric = "euclidean", seed = 42L) {
  n_focal <- length(focal_cells)
  resolution <- max(1L, min(as.integer(resolution), n_focal))

  # Validate stateCol when supplied
  if (!is.null(stateCol) && !(stateCol %in% colnames(sce@meta.data))) {
    stop(sprintf("Specified stateCol '%s' not found in sce@meta.data.", stateCol))
  }

  # Extract focal expression matrix by cell names
  ExpCell_raw <- as.matrix(
    .get_expr_matrix(sce, layer = layer, assay = assay,
                    features = markerGene, cells = focal_cells)
  )
  focal_cells <- colnames(ExpCell_raw)

  # Mode A: User-supplied multi-dimensional coordinates (2D/3D spatial, UMAP, diffusion, branching)
  if (!is.null(coords)) {
    coords_mat <- .align_focal_coords(coords, sce, focal_cells)
    # Normalize coordinate axes cleanly
    ranges <- apply(coords_mat, 2, function(v) diff(range(v)))
    max_span <- max(ranges, 1e-12)
    coords_scaled <- sweep(coords_mat, 2, apply(coords_mat, 2, min), "-") / max_span

    if (!is.null(stateCol)) {
      cell_state <- as.character(sce@meta.data[focal_cells, stateCol])
      if (any(is.na(cell_state))) stop("NA values found in 'stateCol' for focal cells.")
      state_names <- unique(cell_state)
    } else if (resolution == 1L) {
      cell_state <- rep("state1", n_focal)
      state_names <- "state1"
    } else if (resolution < n_focal) {
      # Locally scope RNG and cap centers at unique coordinate rows
      has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit({
        if (has_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
      }, add = TRUE)
      n_uniq <- nrow(unique(coords_scaled))
      k_cl <- min(resolution, n_uniq)
      if (k_cl < n_uniq && k_cl > 1L) {
        set.seed(seed)
        km <- stats::kmeans(coords_scaled, centers = k_cl, iter.max = 50, nstart = 5)
        cell_state <- paste0("state", km$cluster)
        state_names <- paste0("state", sort(unique(km$cluster)))
      } else {
        # Exact unique-coordinate grouping when k_cl >= n_uniq
        key <- apply(coords_scaled, 1, paste, collapse = "|")
        u_key <- unique(key)
        cell_state <- paste0("state", match(key, u_key))
        state_names <- paste0("state", seq_along(u_key))
      }
    } else {
      cell_state <- paste0("state", seq_len(n_focal))
      state_names <- cell_state
    }

    ExpBin <- .fast_group_means(ExpCell_raw, cell_state, group_order = state_names)
    StateCoords <- do.call(rbind, lapply(state_names, function(s) {
      colMeans(coords_scaled[cell_state == s, , drop = FALSE])
    }))
    rownames(StateCoords) <- state_names
    colnames(StateCoords) <- if (!is.null(colnames(coords_mat))) colnames(coords_mat) else paste0("dim", seq_len(ncol(coords_scaled)))

    if (!is.null(distMatrix)) {
      D_bin <- validate_dist_matrix(distMatrix, state_names)
    } else {
      D_bin <- compute_state_distances(StateCoords, metric = distMetric)
    }
    d_max <- max(D_bin, 1e-12)
    D_bin_norm <- D_bin / d_max

    return(list(
      is_1d = (ncol(coords_scaled) == 1L) && is.null(distMatrix),
      TimeBin = if (ncol(coords_scaled) == 1L) stats::setNames(StateCoords[, 1], state_names) else NULL,
      StateCoords = StateCoords,
      D_bin = D_bin_norm,
      ExpBin = ExpBin,
      ExpCell = ExpCell_raw,
      cell_state = cell_state,
      cell_trajectory = coords_scaled,
      state_names = state_names,
      has_custom_dist = !is.null(distMatrix)
    ))
  }

  # Mode B: stateCol-only mode without coords or cell_trajectory
  has_traj <- "cell_trajectory" %in% colnames(sce@meta.data)
  if (!is.null(stateCol) && !has_traj) {
    cell_state <- as.character(sce@meta.data[focal_cells, stateCol])
    if (any(is.na(cell_state))) stop("NA values found in 'stateCol' for focal cells.")
    state_names <- unique(cell_state)
    ExpBin <- .fast_group_means(ExpCell_raw, cell_state, group_order = state_names)
    if (!is.null(distMatrix)) {
      D_bin <- validate_dist_matrix(distMatrix, state_names)
      D_bin_norm <- D_bin / max(D_bin, 1e-12)
    } else {
      # No geometry supplied -> unit discrete distance matrix (0 on diag, 1 off diag)
      M_s <- length(state_names)
      D_bin_norm <- matrix(1.0, M_s, M_s, dimnames = list(state_names, state_names))
      diag(D_bin_norm) <- 0.0
    }
    return(list(
      is_1d = FALSE,
      TimeBin = NULL,
      StateCoords = NULL,
      D_bin = D_bin_norm,
      ExpBin = ExpBin,
      ExpCell = ExpCell_raw,
      cell_state = cell_state,
      cell_trajectory = NULL,
      state_names = state_names,
      has_custom_dist = !is.null(distMatrix)
    ))
  }

  # Mode C: Classic 1D cell_trajectory
  traj_col <- sce@meta.data[focal_cells, "cell_trajectory"]
  if (is.factor(traj_col)) {
    stop("'cell_trajectory' is a factor; please convert it to a numeric vector explicitly.")
  }
  traj_raw <- as.numeric(traj_col)
  if (any(!is.finite(traj_raw))) {
    stop("Non-finite (NA/NaN/Inf) values found in 'cell_trajectory' for the focal cell type.")
  }
  names(traj_raw) <- focal_cells
  ord <- order(traj_raw, decreasing = FALSE)
  traj_ord <- traj_raw[ord]
  focal_ord <- focal_cells[ord]
  ExpCell <- ExpCell_raw[, ord, drop = FALSE]

  t_range <- diff(range(traj_ord))
  traj_norm <- if (t_range > 0) (traj_ord - min(traj_ord)) / t_range else rep(0.5, length(traj_ord))

  if (!is.null(stateCol)) {
    cell_state <- as.character(sce@meta.data[focal_ord, stateCol])
    if (any(is.na(cell_state))) stop("NA values found in 'stateCol' for focal cells.")
    med_by_st <- tapply(traj_ord, cell_state, stats::median)
    state_names <- names(sort(med_by_st))
  } else {
    cell_state <- Partition_cell_trajectory(traj_ord, nbins = resolution)
    u_bins <- unique(cell_state)
    bin_nums <- suppressWarnings(as.numeric(sub("^bin", "", u_bins)))
    state_names <- u_bins[order(bin_nums)]
  }

  ExpBin <- .fast_group_means(ExpCell, cell_state, group_order = state_names)
  TimeBin <- vapply(state_names, function(b) stats::median(traj_ord[cell_state == b]), numeric(1))
  TimeBin_norm <- vapply(state_names, function(b) stats::median(traj_norm[cell_state == b]), numeric(1))
  StateCoords <- matrix(TimeBin, ncol = 1, dimnames = list(state_names, "cell_trajectory"))

  if (!is.null(distMatrix)) {
    D_bin <- validate_dist_matrix(distMatrix, state_names)
    D_bin_norm <- D_bin / max(D_bin, 1e-12)
  } else {
    D_bin <- as.matrix(stats::dist(TimeBin_norm))
    # Consistent diameter normalization across 1D and multi-D
    D_bin_norm <- if (max(D_bin) > 1e-12) D_bin / max(D_bin) else D_bin
  }

  list(
    is_1d = is.null(distMatrix),
    TimeBin = TimeBin,
    StateCoords = StateCoords,
    D_bin = D_bin_norm,
    ExpBin = ExpBin,
    ExpCell = ExpCell,
    cell_state = cell_state,
    cell_trajectory = matrix(traj_norm, ncol = 1, dimnames = list(focal_ord, "cell_trajectory")),
    state_names = state_names,
    has_custom_dist = !is.null(distMatrix)
  )
}

#' Precompute exact linear smoother matrix S_loess (M x M) for 1D LOESS
#' @keywords internal
build_loess_smoother_matrix <- function(TimeBin, span = 0.35) {
  M <- length(TimeBin)
  if (M < 5L || length(unique(TimeBin)) < 4L) return(NULL)
  I_M <- diag(M)
  S <- tryCatch({
    mat <- apply(I_M, 2, function(e_k) {
      suppressWarnings(stats::predict(stats::loess(e_k ~ TimeBin, span = span)))
    })
    if (is.null(dim(mat)) || nrow(mat) != M || ncol(mat) != M || any(!is.finite(mat))) return(NULL)
    mat
  }, error = function(e) NULL)
  S
}

#' Build explicit linear smoother matrix S (M x M) for loess, kernel, or neighbor smoothing
#' Using a single explicit linear operator ensures identical behavior for estimates,
#' SE propagation (S Sigma S^T), and permutations.
#' @keywords internal
build_smoother_matrix <- function(M, smoothMethod = c("loess", "neighbor", "kernel"),
                                  neighbor = 5L, span = 0.35, TimeBin = NULL, D_bin = NULL) {
  smoothMethod <- match.arg(smoothMethod)
  if (M <= 1L) return(diag(1.0, M))

  if (smoothMethod == "loess") {
    if (!is.null(TimeBin) && length(TimeBin) == M && M >= 5L) {
      S <- build_loess_smoother_matrix(TimeBin, span = span)
      if (!is.null(S)) return(S)
    }
    # Explicit fallback to kernel if LOESS is infeasible (e.g. multi-D or too few unique points)
    smoothMethod <- "kernel"
  }

  if (smoothMethod == "kernel") {
    if (is.null(D_bin)) {
      D_bin <- if (!is.null(TimeBin)) {
        d0 <- as.matrix(stats::dist(TimeBin))
        d0 / max(d0, 1e-12)
      } else {
        as.matrix(stats::dist(seq_len(M) / M))
      }
    }
    bw <- max(span * 0.35, 1e-4)
    W <- exp(-0.5 * (D_bin / bw)^2)
    return(W / rowSums(W))
  }

  # Neighbor mean smoothing (works on both 1D TimeBin and multi-D D_bin)
  num <- max(1L, min(as.integer(neighbor), max(1L, round(M * 0.2))))
  W <- matrix(0.0, M, M)
  for (i in seq_len(M)) {
    if (!is.null(D_bin)) {
      nbrs <- order(D_bin[i, ], seq_len(M))[seq_len(num)]
    } else if (!is.null(TimeBin)) {
      nbrs <- order(abs(TimeBin[i] - TimeBin), seq_len(M))[seq_len(num)]
    } else {
      nbrs <- order(abs(seq_len(M) - i))[seq_len(num)]
    }
    W[i, nbrs] <- 1.0 / length(nbrs)
  }
  W
}

#' Smooth estimated cell-state abundances via explicit linear smoother matrix
#' @keywords internal
smooth_abundance <- function(abundance, smoothMethod = c("loess", "neighbor", "kernel"),
                             neighbor = 5L, span = 0.35, TimeBin = NULL, D_bin = NULL,
                             smoother_mat = NULL) {
  smoothMethod <- match.arg(smoothMethod)
  abundance <- as.matrix(abundance)
  rn <- rownames(abundance)
  cn <- colnames(abundance)
  M <- nrow(abundance)
  N <- ncol(abundance)
  if (M <= 1L || N == 0L) return(abundance)

  S_mat <- if (!is.null(smoother_mat)) {
    smoother_mat
  } else {
    build_smoother_matrix(M, smoothMethod = smoothMethod, neighbor = neighbor,
                          span = span, TimeBin = TimeBin, D_bin = D_bin)
  }

  res <- matrix(NA_real_, nrow = M, ncol = N, dimnames = list(rn, cn))
  for (j in seq_len(N)) {
    yj <- abundance[, j]
    fin <- is.finite(yj)
    if (all(fin)) {
      res[, j] <- as.vector(S_mat %*% yj)
    } else if (any(fin)) {
      bad_rows <- rowSums(abs(S_mat[, !fin, drop = FALSE]) > 0) > 0
      yj_zero <- ifelse(fin, yj, 0.0)
      out_j <- as.vector(S_mat %*% yj_zero)
      out_j[bad_rows] <- NA_real_
      res[, j] <- out_j
    }
  }
  res
}

#' Normalize cell-state abundances to fractional abundances [0, 1] summing to 1
#' Handles failed/NA and zero-signal columns explicitly according to zeroPolicy.
#' @keywords internal
normalize_abundance <- function(abundance, method = c("truncate", "shift_neg", "orig"),
                                zeroPolicy = c("na", "uniform", "zero")) {
  method <- match.arg(method)
  zeroPolicy <- match.arg(zeroPolicy)
  abundance <- as.matrix(abundance)
  rn <- rownames(abundance)
  cn <- colnames(abundance)
  M <- nrow(abundance)
  res <- matrix(NA_real_, nrow = M, ncol = ncol(abundance), dimnames = list(rn, cn))

  fill_zero <- function() {
    if (zeroPolicy == "na") rep(NA_real_, M)
    else if (zeroPolicy == "uniform") rep(1.0 / M, M)
    else rep(0.0, M)
  }

  for (j in seq_len(ncol(abundance))) {
    x <- abundance[, j]
    if (any(!is.finite(x))) {
      res[, j] <- NA_real_
      next
    }
    scale_x <- max(abs(x))
    if (scale_x == 0.0) {
      # Zero-signal / all-zero vector has undefined relative composition
      res[, j] <- fill_zero()
      next
    }
    if (method == "truncate") {
      v <- pmax(x, 0.0)
      v_max <- max(v)
      if (v_max > 0.0) {
        v_s <- v / v_max
        res[, j] <- v_s / sum(v_s)
      } else {
        res[, j] <- fill_zero()
      }
    } else if (method == "shift_neg") {
      mn <- min(x)
      v <- if (mn < 0.0) x - mn else x
      v_max <- max(v)
      res[, j] <- if (v_max > 0.0) { v_s <- v / v_max; v_s / sum(v_s) } else fill_zero()
    } else {
      # Legacy v1.0 behavior (+ abs(min))
      v <- x + abs(min(x))
      v_max <- max(v)
      res[, j] <- if (v_max > 0.0) { v_s <- v / v_max; v_s / sum(v_s) } else fill_zero()
    }
  }
  res
}
