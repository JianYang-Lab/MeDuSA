"""Core deconvolution engines for MeDuSA v2.0 (GP-MAP+, GP-BLUP, LMM-GLS + Woodbury CAR)."""

from __future__ import annotations

import warnings
from typing import Any, Sequence

import anndata as ad
import numpy as np
import pandas as pd
from scipy import linalg, optimize
from scipy.spatial.distance import cdist, pdist, squareform
from sklearn.cluster import KMeans

from .anndata_io import align_focal_coords, fast_group_means, get_expr_matrix
from .kernels import (
    build_kernel_lowrank,
    compute_A_car_woodbury,
    compute_cell_density_scale,
    compute_gene_weights,
    compute_state_distances,
    make_kernel_matrix,
    reduce_full_rank_X,
    validate_dist_matrix,
)
from .markers import partition_cell_trajectory
from .reml import spectral_gls_batch, spectral_gp_blup_batch, spectral_reml_batch


def prepare_fix_cov(
    adata: ad.AnnData,
    marker_genes: Sequence[str],
    fix_cov: pd.DataFrame | None,
    adj: bool,
    focal_cells: Sequence[str],
    cell_type_col: str = "cell_type",
    layer: str | None = None,
) -> pd.DataFrame:
    """Construct full-rank fixed-effect covariate design matrix (genes x covariates)."""
    genes = [str(g) for g in marker_genes]
    G = len(genes)
    intercept = np.ones((G, 1), dtype=np.float64)

    if adj:
        if fix_cov is None:
            focal_set = set(str(c) for c in focal_cells)
            obs_names_str = adata.obs_names.astype(str)
            ct_raw_all = adata.obs[cell_type_col]
            other_mask = (~obs_names_str.isin(focal_set)) & ct_raw_all.notna().to_numpy()
            other_cells = obs_names_str[other_mask].tolist()
            if len(other_cells) > 0:
                other_mat, _, _ = get_expr_matrix(
                    adata, layer=layer, features=genes, cells=other_cells, as_dense=False
                )
                other_ct = ct_raw_all.iloc[np.flatnonzero(other_mask)].astype(str).to_numpy()
                cov_mat, ct_names = fast_group_means(other_mat, other_ct)
                df_cov = pd.DataFrame(
                    np.hstack([intercept, cov_mat]),
                    index=genes,
                    columns=["Intercept"] + ct_names,
                )
            else:
                df_cov = pd.DataFrame(intercept, index=genes, columns=["Intercept"])
        else:
            if not isinstance(fix_cov, pd.DataFrame):
                raise TypeError("User-supplied 'fix_cov' must be a pandas DataFrame with gene index.")
            fc = fix_cov.copy()
            fc.index = fc.index.astype(str)
            missing_g = [g for g in genes if g not in fc.index]
            if missing_g:
                raise ValueError(f"User-supplied 'fix_cov' is missing marker genes (e.g. {missing_g[0]!r}).")
            sub_cov = fc.loc[genes].to_numpy(dtype=np.float64)
            if not np.all(np.isfinite(sub_cov)):
                raise ValueError("User-supplied 'fix_cov' contains non-finite (NaN/Inf) values.")
            df_cov = pd.DataFrame(
                np.hstack([intercept, sub_cov]),
                index=genes,
                columns=["Intercept"] + [str(c) for c in fc.columns],
            )
    else:
        df_cov = pd.DataFrame(intercept, index=genes, columns=["Intercept"])

    vals = df_cov.to_numpy(dtype=np.float64)
    if not np.all(np.isfinite(vals)):
        raise ValueError("Fixed-effect covariate matrix contains non-finite values.")

    if df_cov.shape[1] > 1:
        sds = np.std(vals[:, 1:], axis=0, ddof=1)
        keep_mask = np.concatenate([[True], np.isfinite(sds) & (sds > 0.0)])
        df_cov = df_cov.iloc[:, keep_mask]

    # Exact column-equilibrated pivoted QR full-rank reduction preserving column names
    X = df_cov.to_numpy(dtype=np.float64)
    if X.shape[1] > 1:
        col_norms = np.linalg.norm(X, axis=0)
        X_eq = X.copy()
        nz = col_norms > 0.0
        if np.any(nz):
            X_eq[:, nz] = X[:, nz] / col_norms[nz]
        _, R, perm = linalg.qr(X_eq, mode="economic", pivoting=True)
        k_min = min(X.shape[0], X.shape[1])
        diag_R = np.abs(np.diag(R[:k_min, :k_min]))
        if diag_R.size == 0 or diag_R[0] <= 0.0:
            raise ValueError("Fixed-effect covariate matrix has zero numerical rank.")
        r = int(np.sum(diag_R > 1e-10 * diag_R[0]))
        keep_idx = np.sort(perm[:r])
        df_cov = df_cov.iloc[:, keep_idx]

    return df_cov


def prepare_focal(
    adata: ad.AnnData,
    resolution: int,
    marker_genes: Sequence[str],
    focal_cells: Sequence[str],
    trajectory_col: str = "cell_trajectory",
    layer: str | None = None,
    coords: np.ndarray | pd.DataFrame | None = None,
    obsm_key: str | None = None,
    state_col: str | None = None,
    dist_matrix: np.ndarray | pd.DataFrame | None = None,
    dist_metric: str = "euclidean",
    seed: int = 42,
) -> dict[str, Any]:
    """Prepare focal single-cell matrices, state profiles, and normalized state distances."""
    focal_list = [str(c) for c in focal_cells]
    n_focal = len(focal_list)
    res_use = max(1, min(int(resolution), n_focal))

    if state_col is not None and state_col not in adata.obs.columns:
        raise KeyError(f"Specified state_col {state_col!r} not found in adata.obs.")

    exp_cell_raw, gene_list, cell_list = get_expr_matrix(
        adata, layer=layer, features=marker_genes, cells=focal_list, as_dense=True
    )

    # Mode A: Multi-dimensional coordinates (coords or obsm_key)
    if coords is not None or obsm_key is not None:
        coords_mat, col_names = align_focal_coords(coords, adata, cell_list, obsm_key=obsm_key)
        ranges = np.ptp(coords_mat, axis=0)
        max_span = max(float(np.max(ranges)), 1e-12)
        coords_scaled = (coords_mat - np.min(coords_mat, axis=0)[None, :]) / max_span

        if state_col is not None:
            st_series = adata.obs.loc[cell_list, state_col]
            if st_series.isna().any():
                raise ValueError("NaN values found in 'state_col' for focal cells.")
            cell_state = st_series.astype(str).to_numpy()
            _, first_idx = np.unique(cell_state, return_index=True)
            state_names = [str(cell_state[i]) for i in np.sort(first_idx)]
        elif res_use == 1:
            cell_state = np.full(n_focal, "state1", dtype=object)
            state_names = ["state1"]
        elif res_use < n_focal:
            uniq_rows, first_idx, inv_uniq = np.unique(
                coords_scaled, axis=0, return_index=True, return_inverse=True
            )
            n_uniq = uniq_rows.shape[0]
            k_cl = min(res_use, n_uniq)
            if 1 < k_cl < n_uniq:
                km = KMeans(n_clusters=k_cl, n_init=5, max_iter=50, random_state=int(seed))
                labels = km.fit_predict(coords_scaled) + 1
                cell_state = np.array([f"state{lab}" for lab in labels], dtype=object)
                state_names = [f"state{lab}" for lab in sorted(np.unique(labels))]
            else:
                order_first = np.argsort(first_idx)
                rank_of_uniq = np.empty(n_uniq, dtype=np.int64)
                rank_of_uniq[order_first] = np.arange(n_uniq, dtype=np.int64)
                first_inv = rank_of_uniq[inv_uniq]
                cell_state = np.array([f"state{i + 1}" for i in first_inv], dtype=object)
                state_names = [f"state{i + 1}" for i in range(n_uniq)]
        else:
            cell_state = np.array([f"state{i + 1}" for i in range(n_focal)], dtype=object)
            state_names = cell_state.tolist()

        exp_bin, _ = fast_group_means(exp_cell_raw, cell_state, group_order=state_names)
        state_coords_arr = np.vstack(
            [np.mean(coords_scaled[cell_state == s], axis=0) for s in state_names]
        )
        state_coords = pd.DataFrame(state_coords_arr, index=state_names, columns=col_names)

        if dist_matrix is not None:
            D_bin = validate_dist_matrix(dist_matrix, state_names)
        else:
            D_bin = compute_state_distances(state_coords_arr, metric=dist_metric)
        D_bin_norm = D_bin / max(float(np.max(D_bin)), 1e-12)

        is_1d = (coords_scaled.shape[1] == 1) and (dist_matrix is None)
        time_bin = pd.Series(state_coords_arr[:, 0], index=state_names, name=col_names[0]) if coords_scaled.shape[1] == 1 else None

        return {
            "is_1d": is_1d,
            "time_bin": time_bin,
            "state_coords": state_coords,
            "D_bin": D_bin_norm,
            "exp_bin": pd.DataFrame(exp_bin, index=gene_list, columns=state_names),
            "exp_cell": pd.DataFrame(exp_cell_raw, index=gene_list, columns=cell_list),
            "cell_state": cell_state,
            "cell_trajectory": coords_scaled,
            "state_names": state_names,
            "has_custom_dist": dist_matrix is not None,
        }

    # Mode B: state_col-only mode without coords or trajectory_col
    has_traj = trajectory_col in adata.obs.columns
    if state_col is not None and not has_traj:
        st_series = adata.obs.loc[cell_list, state_col]
        if st_series.isna().any():
            raise ValueError("NaN values found in 'state_col' for focal cells.")
        cell_state = st_series.astype(str).to_numpy()
        _, first_idx = np.unique(cell_state, return_index=True)
        state_names = [str(cell_state[i]) for i in np.sort(first_idx)]
        exp_bin, _ = fast_group_means(exp_cell_raw, cell_state, group_order=state_names)
        if dist_matrix is not None:
            D_bin = validate_dist_matrix(dist_matrix, state_names)
            D_bin_norm = D_bin / max(float(np.max(D_bin)), 1e-12)
        else:
            M_s = len(state_names)
            D_bin_norm = np.ones((M_s, M_s), dtype=np.float64)
            np.fill_diagonal(D_bin_norm, 0.0)
        return {
            "is_1d": False,
            "time_bin": None,
            "state_coords": None,
            "D_bin": D_bin_norm,
            "exp_bin": pd.DataFrame(exp_bin, index=gene_list, columns=state_names),
            "exp_cell": pd.DataFrame(exp_cell_raw, index=gene_list, columns=cell_list),
            "cell_state": cell_state,
            "cell_trajectory": None,
            "state_names": state_names,
            "has_custom_dist": dist_matrix is not None,
        }

    # Mode C: Classic 1D trajectory
    traj_series = adata.obs.loc[cell_list, trajectory_col]
    if isinstance(traj_series.dtype, pd.CategoricalDtype):
        raise TypeError(f"{trajectory_col!r} is categorical; convert it to a numeric column explicitly.")
    traj_raw = traj_series.to_numpy(dtype=np.float64)
    if not np.all(np.isfinite(traj_raw)):
        raise ValueError(f"Non-finite (NaN/Inf) values found in {trajectory_col!r} for the focal cell type.")

    ord_idx = np.argsort(traj_raw, kind="mergesort")
    traj_ord = traj_raw[ord_idx]
    focal_ord = [cell_list[i] for i in ord_idx]
    exp_cell_ord = exp_cell_raw[:, ord_idx]

    t_range = float(np.ptp(traj_ord))
    traj_norm = ((traj_ord - float(np.min(traj_ord))) / t_range) if t_range > 0.0 else np.full(n_focal, 0.5, dtype=np.float64)

    if state_col is not None:
        st_series = adata.obs.loc[focal_ord, state_col]
        if st_series.isna().any():
            raise ValueError("NaN values found in 'state_col' for focal cells.")
        cell_state = st_series.astype(str).to_numpy()
        uniq_st = list(dict.fromkeys(cell_state.tolist()))
        med_by_st = {s: float(np.median(traj_ord[cell_state == s])) for s in uniq_st}
        state_names = sorted(uniq_st, key=lambda s: med_by_st[s])
    else:
        cell_state = partition_cell_trajectory(traj_ord, nbins=res_use)
        uniq_bins = list(dict.fromkeys(cell_state.tolist()))
        state_names = sorted(uniq_bins, key=lambda b: int(b[3:]) if b.startswith("bin") and b[3:].isdigit() else b)

    exp_bin, _ = fast_group_means(exp_cell_ord, cell_state, group_order=state_names)
    time_bin_vals = np.array([float(np.median(traj_ord[cell_state == b])) for b in state_names], dtype=np.float64)
    time_bin_norm = np.array([float(np.median(traj_norm[cell_state == b])) for b in state_names], dtype=np.float64)
    time_bin = pd.Series(time_bin_vals, index=state_names, name=trajectory_col)
    state_coords = pd.DataFrame(time_bin_vals[:, None], index=state_names, columns=[trajectory_col])

    if dist_matrix is not None:
        D_bin = validate_dist_matrix(dist_matrix, state_names)
        D_bin_norm = D_bin / max(float(np.max(D_bin)), 1e-12)
    else:
        D_bin = squareform(pdist(time_bin_norm[:, None])) if len(state_names) > 1 else np.zeros((1, 1), dtype=np.float64)
        d_max = float(np.max(D_bin))
        D_bin_norm = (D_bin / d_max) if d_max > 1e-12 else D_bin

    return {
        "is_1d": dist_matrix is None,
        "time_bin": time_bin,
        "state_coords": state_coords,
        "D_bin": D_bin_norm,
        "exp_bin": pd.DataFrame(exp_bin, index=gene_list, columns=state_names),
        "exp_cell": pd.DataFrame(exp_cell_ord, index=gene_list, columns=focal_ord),
        "cell_state": cell_state,
        "cell_trajectory": traj_norm[:, None],
        "state_names": state_names,
        "has_custom_dist": dist_matrix is not None,
    }


def decov_lmm_gls(
    bulk: pd.DataFrame,
    exp_cell: pd.DataFrame,
    exp_bin: pd.DataFrame,
    covariates: pd.DataFrame,
    cell_trajectory: np.ndarray | None,
    cell_state: np.ndarray | None = None,
    car: bool = False,
    phi: Sequence[float] = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
    car_bw: float = 1.0,
    car_zero_diag: bool = False,
    gene_weight: str = "sqrt",
    density_balance: str = "none",
    seed: int = 42,
) -> dict[str, Any]:
    """Core Engine 1: Exact Error-Contrast Spectral LMM-GLS with optional Woodbury CAR."""
    Y = bulk.to_numpy(dtype=np.float64)
    Z = exp_cell.to_numpy(dtype=np.float64)
    E = exp_bin.to_numpy(dtype=np.float64)
    X = reduce_full_rank_X(covariates.to_numpy(dtype=np.float64))

    if car and (not np.isfinite(car_bw) or car_bw <= 0.0):
        raise ValueError("'car_bw' must be strictly positive.")

    w_g = compute_gene_weights(E, gene_weight)
    Y_w = Y * w_g[:, None]
    Z_w = Z * w_g[:, None]
    E_w = E * w_g[:, None]
    X_w = reduce_full_rank_X(X * w_g[:, None])

    M = E_w.shape[1]
    N = Y_w.shape[1]
    c_n = Z_w.shape[1]

    c_scale = compute_cell_density_scale(cell_state, density_balance) if cell_state is not None else None
    Z_use = Z_w * c_scale[None, :] if c_scale is not None else Z_w

    A_indep = (Z_use @ Z_use.T) / float(c_n)
    A_list: list[np.ndarray] = [0.5 * (A_indep + A_indep.T)]
    cand_labels: list[str] = ["indep"]
    cand_families: list[str] = ["indep"]
    cand_phi_vals: list[float] = [0.0]

    if car and cell_trajectory is not None:
        phi_valid = [float(p) for p in phi if np.isfinite(p) and 0.0 <= float(p) < 1.0]
        if not phi_valid:
            raise ValueError("'phi' must contain finite values in [0, 1).")
        ct_arr = np.asarray(cell_trajectory, dtype=np.float64)
        if ct_arr.ndim == 2 and ct_arr.shape[1] > 1:
            u_pts = np.unique(ct_arr, axis=0)
            r_lm = min(60, u_pts.shape[0])
            if 1 < r_lm < u_pts.shape[0]:
                km = KMeans(n_clusters=r_lm, n_init=5, max_iter=30, random_state=int(seed))
                lm_pts = km.fit(ct_arr).cluster_centers_
            else:
                lm_pts = u_pts
            D_cm = cdist(ct_arr, lm_pts, metric="euclidean")
            D_mm = squareform(pdist(lm_pts, metric="euclidean")) if lm_pts.shape[0] > 1 else np.zeros((1, 1))
            K_cm = np.exp(-0.5 * (D_cm / car_bw) ** 2)
            K_mm = np.exp(-0.5 * (D_mm / car_bw) ** 2)
            eigvals, eigvecs = linalg.eigh(0.5 * (K_mm + K_mm.T))
            keep = eigvals > 1e-10 * max(float(np.max(eigvals)), 1e-15)
            Q = K_cm @ (eigvecs[:, keep] * (1.0 / np.sqrt(eigvals[keep]))[None, :])
            h = np.sum(Q * Q, axis=1)
            d_full = Q @ np.sum(Q, axis=0)
            max_diag_err = float(np.max(np.abs(1.0 - h)))
            if max_diag_err > 1e-2 and c_n <= 4000:
                D_cc = squareform(pdist(ct_arr, metric="euclidean"))
                W_dense = np.exp(-0.5 * (D_cc / car_bw) ** 2)
                if car_zero_diag:
                    np.fill_diagonal(W_dense, 0.0)
                lr = {"exact_dense": True, "W": W_dense, "d_vec": np.sum(W_dense, axis=1), "max_diag_err": 0.0}
            else:
                lr = {
                    "exact_dense": False,
                    "Q": Q,
                    "d_base": (d_full - h) if car_zero_diag else d_full,
                    "diag_shift": h if car_zero_diag else np.zeros(c_n, dtype=np.float64),
                    "max_diag_err": max_diag_err,
                }
        else:
            lr = build_kernel_lowrank(ct_arr.ravel(), ell=car_bw, zero_diag=car_zero_diag)

        n_car_added = 0
        for ph in phi_valid:
            Ac = compute_A_car_woodbury(Z_w, lr, phi=ph, cell_scale=c_scale)
            if Ac is not None:
                A_list.append(Ac)
                cand_labels.append(f"car_{ph:g}")
                cand_families.append("car")
                cand_phi_vals.append(ph)
                n_car_added += 1
        if n_car_added == 0:
            warnings.warn(
                "All CAR candidates were degenerate at the supplied car_bw/phi; "
                "falling back to independent-cell LMM.",
                RuntimeWarning,
            )
    elif car and cell_trajectory is None:
        warnings.warn(
            "car=True requires cell trajectory or coordinates; falling back to independent-cell LMM.",
            RuntimeWarning,
        )

    precomp = []
    for Ak in A_list:
        eigvals, U = linalg.eigh(Ak)
        lam = np.maximum(eigvals, 0.0)
        Y_t = U.T @ Y_w
        X_t = U.T @ X_w
        E_t = U.T @ E_w
        fit = spectral_reml_batch(Y_t, X_t, lam)
        precomp.append({"lam": lam, "Y_t": Y_t, "X_t": X_t, "E_t": E_t, "fit": fit})

    logL_mat = np.column_stack(
        [np.where(pc["fit"]["ok"], pc["fit"]["logL"], -np.inf) for pc in precomp]
    )
    fit_ok = np.any(np.isfinite(logL_mat), axis=1)
    unident_vec = (~fit_ok) & np.all(
        np.column_stack([pc["fit"]["unidentifiable"] for pc in precomp]), axis=1
    )
    best_k = np.full(N, -1, dtype=np.int64)
    if np.any(fit_ok):
        best_k[fit_ok] = np.argmax(logL_mat[fit_ok], axis=1)

    beta_mat = np.full((M, N), np.nan, dtype=np.float64)
    se_mat = np.full((M, N), np.nan, dtype=np.float64)
    ident_mat = np.zeros((M, N), dtype=bool)
    sg2_vec = np.full(N, np.nan, dtype=np.float64)
    se2_vec = np.full(N, np.nan, dtype=np.float64)
    logL_vec = np.full(N, np.nan, dtype=np.float64)
    sel_lbl: list[str | None] = [None] * N
    sel_fam: list[str | None] = [None] * N
    sel_phi = np.full(N, np.nan, dtype=np.float64)

    for k in np.unique(best_k[best_k >= 0]):
        idx = np.where(best_k == k)[0]
        pc = precomp[int(k)]
        gls = spectral_gls_batch(
            pc["Y_t"][:, idx],
            pc["X_t"],
            pc["E_t"],
            pc["fit"]["sg2"][idx],
            pc["fit"]["se2"][idx],
            pc["lam"],
        )
        beta_mat[:, idx] = gls["beta"]
        se_mat[:, idx] = gls["se"]
        ident_mat[:, idx] = gls["identifiable"]
        sg2_vec[idx] = pc["fit"]["sg2"][idx]
        se2_vec[idx] = pc["fit"]["se2"][idx]
        logL_vec[idx] = pc["fit"]["logL"][idx]
        for j in idx:
            sel_lbl[int(j)] = cand_labels[int(k)]
            sel_fam[int(j)] = cand_families[int(k)]
            sel_phi[int(j)] = cand_phi_vals[int(k)]

    state_names = list(exp_bin.columns)
    sample_names = list(bulk.columns)
    return {
        "abundance": pd.DataFrame(beta_mat, index=state_names, columns=sample_names),
        "se": pd.DataFrame(se_mat, index=state_names, columns=sample_names),
        "model_info": {
            "model": "lmm_gls",
            "car": car,
            "phi_grid": list(phi),
            "car_bw": car_bw,
            "car_zero_diag": car_zero_diag,
            "gene_weight": gene_weight,
            "density_balance": density_balance,
            "selected_candidate": pd.Series(sel_lbl, index=sample_names),
            "selected_cov_family": pd.Series(sel_fam, index=sample_names),
            "selected_phi": pd.Series(sel_phi, index=sample_names),
            "sg2": pd.Series(sg2_vec, index=sample_names),
            "se2": pd.Series(se2_vec, index=sample_names),
            "logL": pd.Series(logL_vec, index=sample_names),
            "fit_ok": pd.Series(fit_ok, index=sample_names),
            "unidentifiable": pd.Series(unident_vec, index=sample_names),
            "seed": int(seed),
            "identifiable": pd.DataFrame(ident_mat, index=state_names, columns=sample_names),
            "gene_weights": pd.Series(w_g, index=bulk.index),
        },
    }


def decov_gp(
    bulk: pd.DataFrame,
    exp_cell: pd.DataFrame,
    exp_bin: pd.DataFrame,
    covariates: pd.DataFrame,
    cell_state: np.ndarray,
    state_names: Sequence[str],
    D_bin: np.ndarray,
    mode: str = "gp_map",
    kernel: str = "exp",
    deshrink: bool = False,
    ell_grid: Sequence[float] = (0.06, 0.12, 0.22, 0.40),
    alpha_het_grid: Sequence[float] = (0.0, 0.05, 0.25, 1.0, 4.0),
    gene_weight: str = "sqrt",
    density_balance: str = "none",
) -> dict[str, Any]:
    """Core Engine 2 & 3: Two-Component GP-BLUP and REML-Calibrated Non-Negative GP-MAP+."""
    if mode not in {"gp_blup", "gp_map"}:
        raise ValueError(f"Unsupported GP mode: {mode!r}.")
    ell_vals = [float(el) for el in ell_grid]
    if not ell_vals or any((not np.isfinite(el)) or el <= 0.0 for el in ell_vals):
        raise ValueError("'ell_grid' must be a non-empty sequence of strictly positive numbers.")
    ah_vals = [float(a) for a in alpha_het_grid]
    if not ah_vals or any((not np.isfinite(a)) or a < 0.0 for a in ah_vals):
        raise ValueError("'alpha_het_grid' must be a non-empty sequence of non-negative numbers.")

    Y = bulk.to_numpy(dtype=np.float64)
    Z = exp_cell.to_numpy(dtype=np.float64)
    E = exp_bin.to_numpy(dtype=np.float64)
    X = reduce_full_rank_X(covariates.to_numpy(dtype=np.float64))

    w_g = compute_gene_weights(E, gene_weight)
    Y_w = Y * w_g[:, None]
    Z_w = Z * w_g[:, None]
    E_w = E * w_g[:, None]
    X_w = reduce_full_rank_X(X * w_g[:, None])

    M = E_w.shape[1]
    N = Y_w.shape[1]
    c_n = Z_w.shape[1]
    st_list = [str(s) for s in state_names]
    st_to_idx = {s: i for i, s in enumerate(st_list)}
    b_map = np.array([st_to_idx[str(s)] for s in cell_state], dtype=np.int64)

    Z_perp = Z_w - E_w[:, b_map]
    c_scale = compute_cell_density_scale(cell_state, density_balance)
    Z_perp_use = Z_perp * c_scale[None, :] if c_scale is not None else Z_perp
    A_het = (Z_perp_use @ Z_perp_use.T) / float(c_n)
    tr_het_raw = float(np.mean(np.diag(A_het)))
    expr_energy = float(np.mean(np.sum(E_w * E_w, axis=1))) / max(M, 1)
    has_het = bool(np.isfinite(tr_het_raw) and tr_het_raw > 1e-12 * max(expr_energy, np.finfo(np.float64).tiny))
    tr_het = tr_het_raw if has_het else 1.0
    A_het_n = (A_het / tr_het) if has_het else np.zeros_like(A_het)

    ah_use_grid = list(dict.fromkeys(ah_vals)) if has_het else [0.0]

    cands = []
    any_projected = False
    for el in ell_vals:
        K_raw, proj, _ = make_kernel_matrix(D_bin, ell=el, kernel=kernel)
        if proj:
            any_projected = True
        eigvals_K, eigvecs_K = linalg.eigh(K_raw)
        dK = np.maximum(eigvals_K, 0.0)
        if mode == "gp_map" and float(np.min(dK)) <= 1e-8 * max(float(np.max(dK)), 1.0):
            eps_k = 1e-6
            K_eff = (1.0 - eps_k) * K_raw + eps_k * np.eye(M, dtype=np.float64)
            K_eff = 0.5 * (K_eff + K_eff.T)
            eigvals_K, eigvecs_K = linalg.eigh(K_eff)
            dK = np.maximum(eigvals_K, 1e-12)
        else:
            K_eff = K_raw

        L_pen = ((1.0 / np.sqrt(dK))[:, None] * eigvecs_K.T) if mode == "gp_map" else None

        A_sig = (E_w @ K_eff @ E_w.T) / float(M)
        tr_sig_raw = float(np.mean(np.diag(A_sig)))
        tr_sig = tr_sig_raw if (np.isfinite(tr_sig_raw) and tr_sig_raw > 0.0) else 1.0
        A_sig_n = A_sig / tr_sig

        for ah in ah_use_grid:
            Ac = A_sig_n + ah * A_het_n
            Ac = 0.5 * (Ac + Ac.T)
            eigvals, U = linalg.eigh(Ac)
            lam = np.maximum(eigvals, 0.0)
            Y_t = U.T @ Y_w
            X_t = U.T @ X_w
            E_t = U.T @ E_w
            fit = spectral_reml_batch(Y_t, X_t, lam)
            cands.append(
                {
                    "ell": el,
                    "ah": ah,
                    "K": K_eff,
                    "L_pen": L_pen,
                    "tr_sig": tr_sig,
                    "lam": lam,
                    "Y_t": Y_t,
                    "X_t": X_t,
                    "E_t": E_t,
                    "fit": fit,
                }
            )

    logL_mat = np.column_stack(
        [np.where(cd["fit"]["ok"], cd["fit"]["logL"], -np.inf) for cd in cands]
    )
    fit_ok = np.any(np.isfinite(logL_mat), axis=1)
    unident_vec = (~fit_ok) & np.all(
        np.column_stack([cd["fit"]["unidentifiable"] for cd in cands]), axis=1
    )
    best_k = np.full(N, -1, dtype=np.int64)
    if np.any(fit_ok):
        best_k[fit_ok] = np.argmax(logL_mat[fit_ok], axis=1)

    ab_mat = np.full((M, N), np.nan, dtype=np.float64)
    se_mat = np.full((M, N), np.nan, dtype=np.float64)
    score_mat = np.full((M, N), np.nan, dtype=np.float64)
    desh_ok_mat = np.zeros((M, N), dtype=bool)
    sel_ell = np.full(N, np.nan, dtype=np.float64)
    sel_ah = np.full(N, np.nan, dtype=np.float64)
    sg2_vec = np.full(N, np.nan, dtype=np.float64)
    se2_vec = np.full(N, np.nan, dtype=np.float64)
    logL_vec = np.full(N, np.nan, dtype=np.float64)
    tr_sig_vec = np.full(N, np.nan, dtype=np.float64)
    zero_sig_vec = np.zeros(N, dtype=bool)

    if mode == "gp_map":
        eig_h_vals, U_h = linalg.eigh(0.5 * (A_het_n + A_het_n.T))
        lam_h = np.maximum(eig_h_vals, 0.0)
        Xh_t = U_h.T @ X_w
        Yh_t = U_h.T @ Y_w
        Eh_t = U_h.T @ E_w

    for k in np.unique(best_k[best_k >= 0]):
        idx = np.where(best_k == k)[0]
        cd = cands[int(k)]
        sg2_sub = cd["fit"]["sg2"][idx]
        se2_sub = cd["fit"]["se2"][idx]
        c_w_sub = sg2_sub / (float(M) * cd["tr_sig"])

        gp_out = spectral_gp_blup_batch(
            cd["Y_t"][:, idx],
            cd["X_t"],
            cd["E_t"],
            cd["K"],
            sg2_sub,
            se2_sub,
            cd["lam"],
            c_w_sub,
        )
        se_mat[:, idx] = gp_out["post_se"]
        score_mat[:, idx] = gp_out["score_dir"]
        desh_ok_mat[:, idx] = gp_out["deshrink_ok"]
        zero_sig_vec[idx] = gp_out["zero_signal"]
        sel_ell[idx] = cd["ell"]
        sel_ah[idx] = cd["ah"]
        tr_sig_vec[idx] = cd["tr_sig"]
        sg2_vec[idx] = sg2_sub
        se2_vec[idx] = se2_sub
        logL_vec[idx] = cd["fit"]["logL"][idx]

        if mode == "gp_blup":
            ab_mat[:, idx] = gp_out["w_deshrunk"] if deshrink else gp_out["w_blup"]
        else:
            L_pen = cd["L_pen"]
            for ii, j in enumerate(idx):
                c_wj = float(c_w_sub[ii])
                if not np.isfinite(c_wj) or c_wj <= 0.0:
                    ab_mat[:, j] = 0.0
                    continue
                su2_n = float(sg2_sub[ii]) * cd["ah"]
                d_R = su2_n * lam_h + float(se2_sub[ii])
                d_R_max = float(np.max(d_R))
                if not np.isfinite(d_R_max):
                    ab_mat[:, j] = np.nan
                    continue
                if d_R_max <= 0.0:
                    sig_scale = max(float(sg2_sub[ii]) * cd["tr_sig"], np.finfo(np.float64).tiny)
                    r_floor = 1e-10 * sig_scale
                else:
                    r_floor = 1e-10 * d_R_max
                inv_sd_h = 1.0 / np.sqrt(np.maximum(d_R, r_floor))
                yw = Yh_t[:, j] * inv_sd_h
                Xw = Xh_t * inv_sd_h[:, None]
                Ew = Eh_t * inv_sd_h[:, None]

                cn_xw = np.linalg.norm(Xw, axis=0)
                Xw_eq = Xw.copy()
                nz_xw = cn_xw > 0.0
                if np.any(nz_xw):
                    Xw_eq[:, nz_xw] = Xw[:, nz_xw] / cn_xw[nz_xw]
                Qx_full, R_x, _ = linalg.qr(Xw_eq, mode="economic", pivoting=True)
                k_min = min(Xw.shape[0], Xw.shape[1])
                diag_Rx = np.abs(np.diag(R_x[:k_min, :k_min]))
                rX = int(np.sum(diag_Rx > 1e-10 * diag_Rx[0])) if (diag_Rx.size > 0 and diag_Rx[0] > 0.0) else 0
                if rX > 0:
                    Qx = Qx_full[:, :rX]
                    yw_p = yw - Qx @ (Qx.T @ yw)
                    Ew_p = Ew - Qx @ (Qx.T @ Ew)
                else:
                    yw_p = yw
                    Ew_p = Ew

                lam_pen = np.sqrt(1.0 / c_wj)
                A_aug = np.vstack([Ew_p, lam_pen * L_pen])
                b_aug = np.concatenate([yw_p, np.zeros(M, dtype=np.float64)])
                w_hat, _ = optimize.nnls(A_aug, b_aug)
                ab_mat[:, j] = w_hat

    sample_names = list(bulk.columns)
    return {
        "abundance": pd.DataFrame(ab_mat, index=st_list, columns=sample_names),
        "se": pd.DataFrame(se_mat, index=st_list, columns=sample_names),
        "model_info": {
            "model": mode,
            "kernel": kernel,
            "deshrink": deshrink,
            "ell_grid": ell_vals,
            "alpha_het_grid": ah_use_grid,
            "gene_weight": gene_weight,
            "density_balance": density_balance,
            "selected_ell": pd.Series(sel_ell, index=sample_names),
            "selected_alpha_het": pd.Series(sel_ah, index=sample_names),
            "tr_sig": pd.Series(tr_sig_vec, index=sample_names),
            "tr_het": tr_het_raw,
            "has_het": has_het,
            "sg2": pd.Series(sg2_vec, index=sample_names),
            "se2": pd.Series(se2_vec, index=sample_names),
            "logL": pd.Series(logL_vec, index=sample_names),
            "fit_ok": pd.Series(fit_ok, index=sample_names),
            "unidentifiable": pd.Series(unident_vec, index=sample_names),
            "zero_signal": pd.Series(zero_sig_vec, index=sample_names),
            "score_dir": pd.DataFrame(score_mat, index=st_list, columns=sample_names),
            "deshrink_ok": pd.DataFrame(desh_ok_mat, index=st_list, columns=sample_names),
            "kernel_projected": any_projected,
            "gene_weights": pd.Series(w_g, index=bulk.index),
        },
    }
