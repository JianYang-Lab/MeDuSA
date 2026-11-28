"""Public Scanpy / AnnData API entry point for MeDuSA v2.0."""

from __future__ import annotations

from typing import Sequence

import anndata as ad
import numpy as np
import pandas as pd

from .anndata_io import align_focal_coords, prepare_bulk
from .deconv import decov_gp, decov_lmm_gls, prepare_fix_cov, prepare_focal
from .kernels import build_smoother_matrix, normalize_abundance, smooth_abundance
from .markers import medusa_marker
from .result import MeDuSAResult


def medusa(
    bulk: pd.DataFrame | ad.AnnData,
    adata: ad.AnnData,
    select_ct: str | Sequence[str],
    resolution: int = 50,
    fix_cov: pd.DataFrame | None = None,
    adj: bool = False,
    marker_genes: Sequence[str] | None = None,
    nbins: int = 10,
    knots: int = 10,
    method: str = "wilcox",
    gene_number: int = 200,
    model: str = "gp_map",
    kernel: str = "exp",
    deshrink: bool = False,
    ell_grid: Sequence[float] = (0.06, 0.12, 0.22, 0.40),
    alpha_het_grid: Sequence[float] = (0.0, 0.05, 0.25, 1.0, 4.0),
    gene_weight: str = "sqrt",
    density_balance: str = "none",
    car: bool = False,
    phi: Sequence[float] = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
    car_bw: float = 1.0,
    car_zero_diag: bool = False,
    smooth: bool | None = None,
    smooth_method: str = "loess",
    span: float = 0.35,
    neighbor: int = 5,
    fractional: bool = False,
    norm_method: str = "truncate",
    zero_policy: str = "na",
    coords: np.ndarray | pd.DataFrame | None = None,
    obsm_key: str | None = None,
    state_col: str | None = None,
    dist_matrix: np.ndarray | pd.DataFrame | None = None,
    dist_metric: str = "euclidean",
    cell_type_col: str = "cell_type",
    trajectory_col: str = "cell_trajectory",
    layer: str | None = None,
    bulk_layer: str | None = None,
    seed: int = 42,
    verbose: bool = True,
) -> MeDuSAResult:
    """Estimate fine-resolution cell-state abundances in bulk RNA-seq using a Scanpy AnnData reference.

    Parameters
    ----------
    bulk : pd.DataFrame or anndata.AnnData
        Bulk RNA-seq expression matrix (genes x samples if DataFrame, or samples x genes if AnnData).
    adata : anndata.AnnData
        Reference scRNA-seq AnnData containing ``adata.obs[cell_type_col]`` and
        ``adata.obs[trajectory_col]`` (for 1D mode) unless ``coords`` / ``obsm_key``
        or ``state_col`` is provided.
    select_ct : str or sequence of str
        Focal cell type label(s) in ``adata.obs[cell_type_col]``.
    resolution : int
        Number of cell-state bins or manifold clusters (default 50).
    fix_cov : pd.DataFrame, optional
        Optional fixed-effect covariate matrix (genes x covariates). Used when ``adj=True``.
    adj : bool
        If True, include other cell types in ``adata`` (or user-supplied ``fix_cov``) as fixed covariates.
    marker_genes : sequence of str, optional
        Signature genes. If None, selected automatically via :func:`medusa.medusa_marker`.
    model : {"gp_map", "gp_blup", "lmm_gls"}
        Deconvolution model (default ``"gp_map"``, REML-calibrated non-negative GP-LMM).
    kernel : {"exp", "matern32", "rbf", "diffusion"}
        Prior state covariance kernel for GP models (default ``"exp"``).
    gene_weight : {"sqrt", "none", "mean", "sd"}
        Working variance-mean gene heteroscedasticity weighting (default ``"sqrt"``).
    fractional : bool
        Normalize estimated abundances per sample to non-negative fractions summing to 1 (default False).
    coords : np.ndarray or pd.DataFrame, optional
        Multi-dimensional single-cell coordinates (cells x d) for branching manifolds.
    obsm_key : str, optional
        Key in ``adata.obsm`` (e.g. ``"X_umap"``) to use as multi-dimensional coordinates.
    state_col : str, optional
        Column in ``adata.obs`` specifying pre-defined cell states or clusters.
    dist_matrix : np.ndarray or pd.DataFrame, optional
        Symmetric non-negative state distance matrix (states x states).
    dist_metric : {"euclidean", "geodesic"}
        Distance metric when ``coords`` / ``obsm_key`` is provided (default ``"euclidean"``).
    cell_type_col : str
        Column name in ``adata.obs`` for cell types (default ``"cell_type"``).
    trajectory_col : str
        Column name in ``adata.obs`` for 1D pseudotime (default ``"cell_trajectory"``; e.g. ``"dpt_pseudotime"``).
    layer : str, optional
        Expression layer in ``adata.layers`` (default None uses ``adata.X``).
    bulk_layer : str, optional
        Expression layer in ``bulk.layers`` when ``bulk`` is an AnnData (default None uses ``bulk.X``).
    """
    if model not in {"gp_map", "gp_blup", "lmm_gls"}:
        raise ValueError(f"Unsupported model {model!r}; choose 'gp_map', 'gp_blup', or 'lmm_gls'.")
    if not isinstance(adata, ad.AnnData):
        raise TypeError("'adata' must be an anndata.AnnData object.")
    if select_ct is None:
        raise ValueError("Please specify the focal cell type using 'select_ct'.")
    if smooth is None:
        smooth = model == "lmm_gls"

    bulk_df = prepare_bulk(bulk, bulk_layer=bulk_layer)

    if cell_type_col not in adata.obs.columns:
        raise KeyError(f"Missing {cell_type_col!r} column in adata.obs.")
    if coords is None and obsm_key is None and state_col is None and trajectory_col not in adata.obs.columns:
        raise KeyError(f"Missing {trajectory_col!r} column in adata.obs.")
    if state_col is not None and state_col not in adata.obs.columns:
        raise KeyError(f"Specified state_col {state_col!r} not found in adata.obs.")
    if layer is not None and layer not in adata.layers:
        raise KeyError(f"Specified layer {layer!r} not found in adata.layers.")

    ct_targets = [str(select_ct)] if isinstance(select_ct, str) else [str(c) for c in select_ct]
    ct_raw = adata.obs[cell_type_col]
    focal_mask = (ct_raw.notna() & ct_raw.astype(str).isin(ct_targets)).to_numpy()
    focal_cells = adata.obs_names.astype(str)[focal_mask].tolist()
    if not focal_cells:
        raise ValueError(f"No cells found with {cell_type_col} in {ct_targets!r}.")

    if verbose:
        layer_lbl = "X" if layer is None else layer
        print(f"MeDuSA v2.0 (model={model!r}, gene_weight={gene_weight!r}, layer={layer_lbl!r})")

    avail_genes = set(adata.var_names.astype(str))
    common_universe = [g for g in bulk_df.index if g in avail_genes]
    if fix_cov is not None and adj:
        if not isinstance(fix_cov, pd.DataFrame):
            raise TypeError("User-supplied 'fix_cov' must be a pandas DataFrame with gene index.")
        fc_genes = set(fix_cov.index.astype(str))
        common_universe = [g for g in common_universe if g in fc_genes]
    if len(common_universe) < 5:
        raise ValueError("Fewer than 5 common genes across bulk, reference AnnData, and covariates.")
    common_set = set(common_universe)

    if marker_genes is None:
        if verbose:
            print("Marker genes not provided; selecting signature genes.")
        focal_coords_df = None
        if coords is not None or obsm_key is not None:
            cm, cnames = align_focal_coords(coords, adata, focal_cells, obsm_key=obsm_key)
            focal_coords_df = pd.DataFrame(cm, index=focal_cells, columns=cnames)
        selected = medusa_marker(
            adata=adata,
            bulk=bulk_df.loc[common_universe],
            gene_number=gene_number,
            nbins=nbins,
            k=knots,
            method=method,
            layer=layer,
            trajectory_col=trajectory_col,
            coords=focal_coords_df,
            state_col=state_col,
            cells=focal_cells,
            seed=seed,
        )
        mk_use = [str(g) for g in selected if str(g) in common_set]
    else:
        mk_use = list(dict.fromkeys(str(g) for g in marker_genes if str(g) in common_set))

    if len(mk_use) < 5:
        raise ValueError("Fewer than 5 common marker genes found across bulk, reference AnnData, and covariates.")
    if verbose:
        print(f"Using {len(mk_use)} common marker genes across {bulk_df.shape[1]} bulk sample(s) and {len(focal_cells)} focal cells.")

    bulk_sub = bulk_df.loc[mk_use]
    covariates = prepare_fix_cov(
        adata=adata,
        marker_genes=mk_use,
        fix_cov=fix_cov,
        adj=adj,
        focal_cells=focal_cells,
        cell_type_col=cell_type_col,
        layer=layer,
    )
    if len(mk_use) <= covariates.shape[1]:
        raise ValueError(
            f"Not enough marker genes ({len(mk_use)}) for full-rank fixed covariates ({covariates.shape[1]}); require G > rank(X)."
        )

    focal = prepare_focal(
        adata=adata,
        resolution=resolution,
        marker_genes=mk_use,
        focal_cells=focal_cells,
        trajectory_col=trajectory_col,
        layer=layer,
        coords=coords,
        obsm_key=obsm_key,
        state_col=state_col,
        dist_matrix=dist_matrix,
        dist_metric=dist_metric,
        seed=seed,
    )

    if model == "lmm_gls":
        fit = decov_lmm_gls(
            bulk=bulk_sub,
            exp_cell=focal["exp_cell"],
            exp_bin=focal["exp_bin"],
            covariates=covariates,
            cell_trajectory=focal["cell_trajectory"],
            cell_state=focal["cell_state"],
            car=car,
            phi=phi,
            car_bw=car_bw,
            car_zero_diag=car_zero_diag,
            gene_weight=gene_weight,
            density_balance=density_balance,
            seed=seed,
        )
    else:
        fit = decov_gp(
            bulk=bulk_sub,
            exp_cell=focal["exp_cell"],
            exp_bin=focal["exp_bin"],
            covariates=covariates,
            cell_state=focal["cell_state"],
            state_names=focal["state_names"],
            D_bin=focal["D_bin"],
            mode=model,
            kernel=kernel,
            deshrink=deshrink,
            ell_grid=ell_grid,
            alpha_het_grid=alpha_het_grid,
            gene_weight=gene_weight,
            density_balance=density_balance,
        )

    raw_ab = fit["abundance"].copy()
    raw_se = fit["se"].copy()
    ab_arr = raw_ab.to_numpy(dtype=np.float64).copy()
    se_arr = raw_se.to_numpy(dtype=np.float64).copy()
    S_smooth_used = None

    if model == "lmm_gls":
        se_status = "conditional_plugin_gls_se"
    elif model == "gp_blup" and not deshrink:
        se_status = "conditional_plugin_gaussian_posterior_sd"
    else:
        se_status = "na_nonlinear_estimator"

    if model == "gp_map" or (model == "gp_blup" and deshrink):
        raw_se.loc[:, :] = np.nan
        se_arr[:, :] = np.nan

    if smooth:
        sm_use = smooth_method
        if (not focal["is_1d"]) and sm_use == "loess":
            sm_use = "kernel"
        tb_arr = None if focal["time_bin"] is None else focal["time_bin"].to_numpy(dtype=np.float64)
        S_smooth_used = build_smoother_matrix(
            M=ab_arr.shape[0],
            smooth_method=sm_use,
            neighbor=neighbor,
            span=span,
            time_bin=tb_arr,
            D_bin=focal["D_bin"],
        )
        ab_arr = smooth_abundance(
            ab_arr,
            smooth_method=sm_use,
            neighbor=neighbor,
            span=span,
            time_bin=tb_arr,
            D_bin=focal["D_bin"],
            smoother_mat=S_smooth_used,
        )
        se_arr[:, :] = np.nan
        se_status = "na_smoothed_postprocessing"

    if fractional:
        ab_arr = normalize_abundance(ab_arr, method=norm_method, zero_policy=zero_policy)
        se_arr[:, :] = np.nan
        se_status = "na_fractional_normalization"

    ab_df = pd.DataFrame(ab_arr, index=raw_ab.index, columns=raw_ab.columns)
    se_df = pd.DataFrame(se_arr, index=raw_se.index, columns=raw_se.columns)

    model_info = dict(fit["model_info"])
    model_info.update(
        {
            "layer": layer,
            "cell_state": focal["cell_state"],
            "state_names": focal["state_names"],
            "D_bin": focal["D_bin"],
            "has_custom_dist": focal["has_custom_dist"],
            "cell_trajectory": focal["cell_trajectory"],
            "smooth": smooth,
            "smooth_method": smooth_method,
            "span": span,
            "neighbor": neighbor,
            "smoother_mat": S_smooth_used,
            "fractional": fractional,
            "norm_method": norm_method,
            "zero_policy": zero_policy,
            "se_status": se_status,
            "seed": int(seed),
        }
    )

    return MeDuSAResult(
        abundance=ab_df,
        se=se_df,
        raw_abundance=raw_ab,
        raw_se=raw_se,
        time_bin=focal["time_bin"],
        state_coords=focal["state_coords"],
        marker_genes=mk_use,
        exp_cell=focal["exp_cell"],
        exp_bulk=bulk_sub,
        covariates=covariates,
        model_info=model_info,
    )
