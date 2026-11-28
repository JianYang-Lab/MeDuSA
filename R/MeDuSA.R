################################################################################
## MeDuSA v2.0: Mixed Model-Based Deconvolution of Cell-State Abundance
## Author: Liyang Song <songliyang@westlake.edu.cn>
################################################################################

#' MeDuSA: Mixed Model-Based Deconvolution of Cell-State Abundance
#'
#' Estimates fine-resolution cell-state abundances in bulk RNA-seq data using a
#' reference scRNA-seq dataset. Supports one-dimensional pseudotime
#' trajectories and branching or multi-dimensional single-cell manifolds.
#'
#' @param bulk A numeric matrix (or data.frame) of bulk RNA-seq expression
#'   (genes x samples). Works for both single-sample and multi-sample cohorts.
#' @param sce A \code{Seurat} object (v3, v4, v5, or v6) containing reference
#'   scRNA-seq data. \code{sce@meta.data} must
#'   include \code{cell_type}, and \code{cell_trajectory} (for 1D mode) unless
#'   \code{coords} or \code{stateCol} is supplied.
#' @param select.ct Character scalar specifying the focal cell type in
#'   \code{sce$cell_type}.
#' @param resolution Integer number of cell-state bins / metacells (default 50).
#' @param fixCov Optional matrix (genes x covariates) of fixed-effect covariates
#'   (e.g., mean profiles of other cell types). Default NULL.
#' @param adj Logical; if TRUE, includes other cell types in \code{sce} (or
#'   user-supplied \code{fixCov}) as fixed-effect covariates. Default FALSE.
#' @param markerGene Optional character vector of signature genes. If NULL,
#'   selected automatically via \code{\link{MeDuSA_marker}}.
#' @param nbins Number of bins used during marker gene selection (default 10).
#' @param knots Number of spline knots for GAM/spline/tradeSeq marker selection (default 10).
#' @param method Marker selection method: \code{"wilcox"}, \code{"gam"},
#'   \code{"spline"}, or \code{"tradeSeq"} (default \code{"wilcox"}).
#' @param family Distribution family for GAM/tradeSeq (default \code{"gaussian"}).
#' @param geneNumber Target number of marker genes (default 200).
#' @param model Deconvolution model:
#'   \itemize{
#'     \item \code{"gp_map"} (default): Gaussian-REML-calibrated non-negative
#'       constrained Henderson mode (GP-MAP+) separating smooth state abundance
#'       (\eqn{E w}, \eqn{w \sim \mathcal{GP}(0, K_\ell)}, \eqn{w \ge 0}) from
#'       within-state individual-cell heterogeneity (\eqn{Z_\perp u_\perp}),
#'       solved via augmented NNLS with automatic REML selection of lengthscale
#'       \eqn{\ell} and heterogeneity ratio.
#'     \item \code{"gp_blup"}: Unconstrained linear Two-Component Gaussian Process
#'       BLUP using the same REML-calibrated effective prior \eqn{K_{\mathrm{eff}}}.
#'     \item \code{"lmm_gls"}: Error-Contrast Spectral 1D REML + FWL-GLS
#'       (marginal state coefficients with optional adaptive Woodbury CAR and
#'       working variance-mean gene weighting).
#'   }
#' @param kernel Kernel function for \code{gp_blup}/\code{gp_map}:
#'   \code{"exp"} (default), \code{"matern32"}, \code{"rbf"}, or
#'   \code{"diffusion"} (guaranteed PSD graph diffusion kernel for general graphs).
#' @param deshrink Logical; for \code{model = "gp_blup"}, divide posterior mean
#'   by positive row sums of the posterior gain matrix (weak/non-positive gains
#'   return NA rather than amplifying numerical noise). Default FALSE.
#' @param ell_grid Numeric vector of candidate lengthscales (on [0,1]-normalized
#'   state distances) for REML selection in \code{gp_blup}/\code{gp_map}.
#' @param alpha_het_grid Numeric vector of non-negative candidate within-state
#'   heterogeneity ratios (includes 0.0 for pure-signal boundary).
#' @param geneWeight Linearity-preserving working gene heteroscedasticity weight:
#'   \code{"sqrt"} (default; \eqn{\omega_g = (\bar{z}_g + c_0)^{-1/2}}),
#'   \code{"none"} (unweighted), \code{"mean"}, or \code{"sd"}.
#' @param densityBalance Optional per-cell inverse-density balancing on covariance
#'   scale: \code{"none"} (default), \code{"sqrt"}, or \code{"inverse"}.
#' @param CAR Logical; for \code{model = "lmm_gls"}, enable adaptive low-rank
#'   Chebyshev-Woodbury CAR random-effect covariance. Default FALSE.
#' @param phi Numeric vector of candidate CAR correlation strengths in [0, 1).
#' @param car_bw Bandwidth for the CAR Gaussian kernel on [0,1]-scaled trajectory
#'   (default 1.0 for v1.0 compatibility).
#' @param car_zero_diag Logical; zero out diagonal of CAR adjacency matrix \eqn{W}
#'   (default FALSE for v1.0 compatibility; TRUE uses exact zero-diagonal degree).
#' @param ncpu Integer number of CPU cores (used for parallel marker selection).
#' @param start Legacy REML initial values (kept for API compatibility).
#' @param maxiter Legacy max iterations (kept for API compatibility).
#' @param smooth Logical; smooth estimated abundances post-hoc. Default TRUE for
#'   \code{"lmm_gls"} and FALSE for \code{"gp_blup"}/\code{"gp_map"} when NULL.
#' @param smoothMethod Smoothing method: \code{"loess"} (1D), \code{"neighbor"},
#'   or \code{"kernel"} (works for 1D and multi-D). Default \code{"loess"}.
#' @param span LOESS span or kernel bandwidth factor (default 0.35).
#' @param neighbor Number of nearest states for \code{smoothMethod = "neighbor"}
#'   (default 5).
#' @param fractional Logical; normalize estimated abundances to non-negative
#'   fractions summing to 1 (default FALSE).
#' @param normMethod Fractional normalization method when \code{fractional = TRUE}:
#'   \code{"truncate"} (default; \code{pmax(x, 0)} then normalize),
#'   \code{"shift_neg"} (shift upward only if \code{min(x) < 0}), or
#'   \code{"orig"} (legacy v1.0 behavior \code{x + abs(min(x))}).
#' @param zeroPolicy Policy when \code{fractional = TRUE} encounters an all-zero
#'   (zero-signal) or strictly negative column under \code{"truncate"}:
#'   \code{"na"} (default; relative composition is undefined), \code{"uniform"},
#'   or \code{"zero"}.
#' @param coords Optional numeric matrix (cells x d) of multi-dimensional coordinates
#'   or manifold embeddings (e.g., UMAP, diffusion map) for multi-dimensional
#'   or branching deconvolution.
#' @param stateCol Optional column name in \code{sce@meta.data} specifying
#'   pre-defined cell states / spots / clusters (works with or without
#'   \code{coords} or \code{cell_trajectory}).
#' @param distMatrix Optional symmetric non-negative M x M distance matrix
#'   between states (row/colnames matching state names).
#' @param distMetric Distance metric when \code{coords} is supplied without
#'   \code{distMatrix}: \code{"euclidean"} (default) or \code{"geodesic"}
#'   (kNN graph shortest-path distance for branching trajectories).
#' @param assay Assay name in \code{sce} (default NULL uses default assay).
#' @param layer Expression layer/slot to extract (default \code{"counts"}).
#' @param verbose Logical; print progress messages (default TRUE).
#'
#' @return A \code{\linkS4class{MeDuSA_Object}} containing estimated abundances,
#'   raw estimates and plug-in SEs (\code{raw_abundance}, \code{raw_se}),
#'   appropriately aligned \code{cell_state_se} (\code{NA} when nonlinear
#'   post-processing invalidates Gaussian plug-in SEs), state coordinates,
#'   marker genes, and full model provenance in \code{@Estimation$ModelInfo}.
#' @export
MeDuSA <- function(bulk,
                   sce,
                   select.ct = NULL,
                   resolution = 50,
                   fixCov = NULL,
                   adj = FALSE,
                   markerGene = NULL,
                   nbins = 10,
                   knots = 10,
                   method = "wilcox",
                   family = "gaussian",
                   geneNumber = 200,
                   model = c("gp_map", "gp_blup", "lmm_gls"),
                   kernel = c("exp", "matern32", "rbf", "diffusion"),
                   deshrink = FALSE,
                   ell_grid = c(0.06, 0.12, 0.22, 0.40),
                   alpha_het_grid = c(0.0, 0.05, 0.25, 1.0, 4.0),
                   geneWeight = c("sqrt", "none", "mean", "sd"),
                   densityBalance = c("none", "sqrt", "inverse"),
                   CAR = FALSE,
                   phi = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
                   ncpu = 1,
                   start = c(1e-3, 1e-3),
                   maxiter = 1e+4,
                   smooth = NULL,
                   smoothMethod = c("loess", "neighbor", "kernel"),
                   span = 0.35,
                   neighbor = 5,
                   fractional = FALSE,
                   normMethod = c("truncate", "shift_neg", "orig"),
                   zeroPolicy = c("na", "uniform", "zero"),
                   car_bw = 1.0,
                   car_zero_diag = FALSE,
                   coords = NULL,
                   stateCol = NULL,
                   distMatrix = NULL,
                   distMetric = c("euclidean", "geodesic"),
                   assay = NULL,
                   layer = "counts",
                   verbose = TRUE) {
  model <- match.arg(model)
  kernel <- match.arg(kernel)
  geneWeight <- match.arg(geneWeight)
  densityBalance <- match.arg(densityBalance)
  smoothMethod <- match.arg(smoothMethod)
  normMethod <- match.arg(normMethod)
  zeroPolicy <- match.arg(zeroPolicy)
  distMetric <- match.arg(distMetric)

  if (is.null(smooth)) {
    smooth <- (model == "lmm_gls")
  }

  # 1) Input validation
  if (!inherits(sce, "Seurat")) {
    stop("'sce' must be a Seurat object.")
  }
  bulk <- as.matrix(bulk)
  if (!is.numeric(bulk)) {
    stop("'bulk' must be a numeric matrix.")
  }
  if (nrow(bulk) == 0L) {
    stop("'bulk' expression matrix has 0 genes (rows).")
  }
  if (ncol(bulk) == 0L) {
    stop("'bulk' expression matrix has 0 samples (columns).")
  }
  if (is.null(rownames(bulk))) {
    stop("'bulk' must have gene rownames.")
  }
  if (any(duplicated(rownames(bulk)))) {
    stop("'bulk' contains duplicate gene rownames.")
  }
  if (any(!is.finite(bulk))) {
    stop("'bulk' contains non-finite (NA/NaN/Inf) entries.")
  }
  if (is.null(colnames(bulk))) {
    colnames(bulk) <- paste0("Sample", seq_len(ncol(bulk)))
  }
  if (any(duplicated(colnames(bulk)))) {
    warning("Duplicate sample names detected in 'bulk'; making them unique.")
    colnames(bulk) <- make.unique(colnames(bulk))
  }

  check_metadata(sce@meta.data, "cell_type")
  if (is.null(coords) && is.null(stateCol)) {
    check_metadata(sce@meta.data, "cell_trajectory")
  }
  if (!is.null(stateCol) && !(stateCol %in% colnames(sce@meta.data))) {
    stop(sprintf("Specified stateCol '%s' not found in sce@meta.data.", stateCol))
  }
  if (is.null(select.ct)) {
    stop("Please specify the cell type using the 'select.ct' argument.")
  }

  assay <- .get_default_assay(sce, assay)
  # Derive available features & cells from the selected assay/layer
  assay_mat_check <- .get_expr_matrix(sce, layer = layer, assay = assay)
  avail_genes <- rownames(assay_mat_check)
  avail_cells <- colnames(assay_mat_check)

  focal_mask <- (sce$cell_type %in% select.ct) & (colnames(sce) %in% avail_cells)
  focal_cells <- colnames(sce)[focal_mask]
  if (length(focal_cells) == 0L) {
    stop("No cells were found with the specified cell type in the selected assay/layer.")
  }

  if (isTRUE(verbose)) {
    message(sprintf("MeDuSA v2.0 (model = '%s', geneWeight = '%s', assay = '%s', layer = '%s')",
                    model, geneWeight, assay, layer))
  }

  # 2) Unified common gene universe (including user fixCov if adj=TRUE)
  common_universe <- intersect(rownames(bulk), avail_genes)
  if (!is.null(fixCov) && isTRUE(adj)) {
    if (is.null(rownames(fixCov))) stop("User-supplied 'fixCov' must have gene rownames.")
    common_universe <- intersect(common_universe, rownames(fixCov))
  }
  if (length(common_universe) < 5L) {
    stop("Fewer than 5 common genes across bulk, reference assay, and covariates.")
  }

  if (is.null(markerGene)) {
    if (isTRUE(verbose)) {
      message("Marker genes not provided; selecting signature genes.")
    }
    focal_coords <- if (!is.null(coords)) .align_focal_coords(coords, sce, focal_cells) else NULL
    markerGene <- MeDuSA_marker(
      sce = sce[, focal_cells],
      bulk = bulk[common_universe, , drop = FALSE],
      geneNumber = geneNumber,
      nbins = nbins,
      family = family,
      k = knots,
      ncpu = ncpu,
      method = method,
      assay = assay,
      layer = if (!is.null(attr(assay_mat_check, "source_layer"))) attr(assay_mat_check, "source_layer") else layer,
      coords = focal_coords,
      stateCol = stateCol
    )
    markerGene <- intersect(as.character(markerGene), common_universe)
  } else {
    markerGene <- intersect(unique(as.character(markerGene)), common_universe)
  }

  if (length(markerGene) < 5L) {
    stop("Fewer than 5 common marker genes found across bulk, reference scRNA-seq, and covariates.")
  }
  if (isTRUE(verbose)) {
    message(sprintf("Using %d common marker genes across %d bulk sample(s) and %d focal cells.",
                    length(markerGene), ncol(bulk), length(focal_cells)))
  }

  # 3) Prepare bulk (strictly preserving matrix shape for 1-column bulk!), full-rank covariates, and states
  bulk_sub <- bulk[markerGene, , drop = FALSE]
  covariates <- prepare_fixCov(sce, markerGene, fixCov, adj, focal_cells,
                               assay = assay, layer = layer, avail_cells = avail_cells)
  if (length(markerGene) <= ncol(covariates)) {
    stop(sprintf("Not enough marker genes (%d) for full-rank fixed covariates (%d); require G > rank(X).",
                 length(markerGene), ncol(covariates)))
  }

  focal <- prepare_focal(
    sce = sce, resolution = resolution, markerGene = markerGene,
    focal_cells = focal_cells, assay = assay, layer = layer,
    coords = coords, stateCol = stateCol, distMatrix = distMatrix,
    distMetric = distMetric
  )

  # 4) Run selected deconvolution engine
  if (model == "lmm_gls") {
    fit <- Decov_lmm_gls(
      bulk = bulk_sub,
      ExpCell = focal$ExpCell,
      ExpBin = focal$ExpBin,
      covariates = covariates,
      cell_trajectory = focal$cell_trajectory,
      cell_state = focal$cell_state,
      CAR = CAR,
      phi = phi,
      car_bw = car_bw,
      car_zero_diag = car_zero_diag,
      geneWeight = geneWeight,
      densityBalance = densityBalance
    )
  } else {
    fit <- Decov_gp(
      bulk = bulk_sub,
      ExpCell = focal$ExpCell,
      ExpBin = focal$ExpBin,
      covariates = covariates,
      cell_state = focal$cell_state,
      state_names = focal$state_names,
      D_bin = focal$D_bin,
      mode = model,
      kernel = kernel,
      deshrink = deshrink,
      ell_grid = ell_grid,
      alpha_het_grid = alpha_het_grid,
      geneWeight = geneWeight,
      densityBalance = densityBalance
    )
  }

  raw_ab <- fit$abundance
  raw_se <- fit$se
  ab <- raw_ab
  se <- raw_se
  S_smooth_used <- NULL
  se_status <- if (model == "lmm_gls") {
    "conditional_plugin_gls_se"
  } else if (model == "gp_blup" && !isTRUE(deshrink)) {
    "conditional_plugin_gaussian_posterior_sd"
  } else {
    "na_nonlinear_estimator"
  }

  # Invalidate Gaussian plug-in SE when raw estimator is nonlinear or rescaled
  if (model == "gp_map" || (model == "gp_blup" && isTRUE(deshrink))) {
    raw_se[,] <- NA_real_
    se[,] <- NA_real_
  }

  # 5) Post-hoc smoothing via explicit linear smoother matrix S
  if (isTRUE(smooth)) {
    sm_use <- smoothMethod
    if (!focal$is_1d && sm_use == "loess") sm_use <- "kernel"
    S_smooth_used <- build_smoother_matrix(
      M = nrow(ab), smoothMethod = sm_use, neighbor = neighbor,
      span = span, TimeBin = focal$TimeBin, D_bin = focal$D_bin
    )
    ab <- smooth_abundance(ab, smoothMethod = sm_use, neighbor = neighbor,
                           span = span, TimeBin = focal$TimeBin, D_bin = focal$D_bin,
                           smoother_mat = S_smooth_used)
    # Without full off-diagonal state error covariance, smoothed SE cannot be copied verbatim
    se[,] <- NA_real_
    se_status <- "na_smoothed_postprocessing"
  }

  # 6) Fractional normalization
  if (isTRUE(fractional)) {
    ab <- normalize_abundance(ab, method = normMethod, zeroPolicy = zeroPolicy)
    se[,] <- NA_real_
    se_status <- "na_fractional_normalization"
  }

  # Store full provenance for exact reproducibility and downstream MANOVA_Pro
  model_info <- fit$model_info
  model_info$assay <- assay
  model_info$layer <- layer
  model_info$cell_state <- focal$cell_state
  model_info$state_names <- focal$state_names
  model_info$D_bin <- focal$D_bin
  model_info$has_custom_dist <- focal$has_custom_dist
  model_info$cell_trajectory <- focal$cell_trajectory
  model_info$smooth <- smooth
  model_info$smoothMethod <- smoothMethod
  model_info$span <- span
  model_info$neighbor <- neighbor
  model_info$smoother_mat <- S_smooth_used
  model_info$fractional <- fractional
  model_info$normMethod <- normMethod
  model_info$zeroPolicy <- zeroPolicy
  model_info$se_status <- se_status

  Make_MeDuSA_Object(
    abundance = ab,
    abundance_se = se,
    raw_abundance = raw_ab,
    raw_se = raw_se,
    TimeBin = focal$TimeBin,
    StateCoords = focal$StateCoords,
    markerGene = markerGene,
    ExpCell = focal$ExpCell,
    ExpBulk = bulk_sub,
    covariates = covariates,
    ModelInfo = model_info
  )
}
