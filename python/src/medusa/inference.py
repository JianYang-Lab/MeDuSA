"""Calibrated downstream inference: MANOVA-PRo and finite-sample spectral RLRT VarExplain."""

from __future__ import annotations

import warnings
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import linalg, stats
from scipy.spatial.distance import pdist, squareform

from .anndata_io import fast_group_means
from .deconv import decov_gp, decov_lmm_gls
from .kernels import build_smoother_matrix, normalize_abundance, reduce_full_rank_X, smooth_abundance
from .reml import spectral_var_explain
from .result import MeDuSAResult


def _make_local_perm_rng(seed: int):
    """Local deterministic Lehmer / Fisher-Yates permutation generator matching R v2.0."""
    s = float(seed)
    if not np.isfinite(s):
        raise ValueError("'seed' must be a finite numeric scalar.")
    mod = 2147483647
    state = (int(abs(np.floor(s))) % (mod - 1)) + 1
    for _ in range(8):
        state = (state * 48271) % mod

    def perm(n: int) -> np.ndarray:
        nonlocal state
        idx = np.arange(n, dtype=np.int64)
        if n <= 1:
            return idx
        for i in range(n - 1, 0, -1):
            span = i + 1
            lim = (mod - 1) - ((mod - 1) % span)
            while True:
                state = (state * 48271) % mod
                u = state - 1
                if u < lim:
                    break
            j = u % span
            idx[i], idx[j] = idx[j], idx[i]
        return idx

    return perm


def _orth_poly_basis(x: np.ndarray, degree: int) -> np.ndarray:
    """Orthonormal degree-1..degree polynomial basis spanning the exact same space as R's stats::poly."""
    x = np.asarray(x, dtype=np.float64).ravel()
    xc = x - float(np.mean(x))
    scale = max(float(np.max(np.abs(xc))), 1e-12)
    xs = xc / scale
    V = np.column_stack([xs ** k for k in range(degree + 1)])
    Q, _ = linalg.qr(V, mode="economic")
    return Q[:, 1 : degree + 1]


def _build_manova_basis(result: MeDuSAResult, degree: int) -> np.ndarray:
    """Build 1D orthogonal polynomial or centered multi-D kernel eigenbasis with tied-space preservation."""
    M = result.abundance.shape[0]
    if not isinstance(degree, (int, np.integer)) or int(degree) < 1:
        raise ValueError("'degree' must be a positive integer.")
    deg = min(int(degree), M - 1)
    if deg < 1:
        raise ValueError("'degree' must be >= 1 and at most the number of cell states - 1.")

    mi = result.model_info
    use_custom_dist = bool(mi.get("has_custom_dist", False)) and (mi.get("D_bin") is not None)
    if (not use_custom_dist) and (result.time_bin is not None):
        tb = result.time_bin.to_numpy(dtype=np.float64)
        if np.unique(tb).size > deg:
            return _orth_poly_basis(tb, deg)

    D_bin = mi.get("D_bin")
    if D_bin is None and result.state_coords is not None:
        d0 = squareform(pdist(result.state_coords.to_numpy(dtype=np.float64)))
        D_bin = d0 / max(float(np.max(d0)), 1e-12)
    if D_bin is None:
        return _orth_poly_basis(np.arange(1, M + 1, dtype=np.float64), deg)

    D_arr = np.asarray(D_bin, dtype=np.float64)
    K = np.exp(-0.5 * (D_arr / 0.25) ** 2)
    K = 0.5 * (K + K.T)
    rm_k = np.mean(K, axis=1)
    K_c = K - rm_k[:, None] - rm_k[None, :] + float(np.mean(K))
    K_c = 0.5 * (K_c + K_c.T)
    eigvals, eigvecs = linalg.eigh(K_c)
    # Sort descending
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]

    keep = np.where(eigvals > 1e-10 * max(float(eigvals[0]), 1e-12))[0]
    k_use = min(deg, keep.size)
    if k_use < 1:
        raise ValueError("Could not construct a non-constant manifold basis.")
    tol_eig = 1e-8 * max(float(eigvals[keep[0]]), 1e-12)
    while k_use < keep.size and abs(float(eigvals[keep[k_use]]) - float(eigvals[keep[k_use - 1]])) <= tol_eig:
        k_use += 1
    return eigvecs[:, keep[:k_use]]


def _align_sample_vector(
    vec: Sequence[Any] | pd.Series | pd.Categorical | Mapping[Any, Any],
    sample_ids: list[str],
    arg_name: str,
) -> tuple[np.ndarray, list[Any] | None]:
    """Validate and strictly align a named or positional sample vector."""
    n_samples = len(sample_ids)
    if isinstance(vec, pd.Series):
        if vec.index.isna().any():
            raise ValueError(f"Named {arg_name!r} must have unique, non-missing, non-empty sample names.")
        s = vec.copy(deep=False)
        s.index = s.index.astype(str)
        if (s.index == "").any() or s.index.duplicated().any():
            raise ValueError(f"Named {arg_name!r} must have unique, non-missing, non-empty sample names.")
        missing = [sid for sid in sample_ids if sid not in s.index]
        if missing:
            raise ValueError(f"Named {arg_name!r} is missing sample IDs present in MeDuSAResult.")
        aligned = s.reindex(sample_ids)
        if aligned.isna().any():
            raise ValueError(f"{arg_name!r} contains missing (NaN) values.")
        cats = list(aligned.cat.categories) if isinstance(aligned.dtype, pd.CategoricalDtype) else None
        return (aligned.to_numpy(), cats)

    if isinstance(vec, Mapping):
        norm_map: dict[str, Any] = {}
        for k, v in vec.items():
            if pd.isna(k):
                raise ValueError(f"Mapping {arg_name!r} contains missing sample key.")
            ks = str(k)
            if ks == "" or ks in norm_map:
                raise ValueError(f"Mapping {arg_name!r} must have unique, non-empty sample names.")
            norm_map[ks] = v
        missing = [sid for sid in sample_ids if sid not in norm_map]
        if missing:
            raise ValueError(f"Mapping {arg_name!r} is missing sample IDs present in MeDuSAResult.")
        arr = np.array([norm_map[sid] for sid in sample_ids], dtype=object)
        if pd.isna(arr).any():
            raise ValueError(f"{arg_name!r} contains missing values.")
        return (arr, None)

    if isinstance(vec, pd.Categorical):
        if len(vec) != n_samples:
            raise ValueError(f"The number of bulk samples ({n_samples}) does not match length of {arg_name!r} ({len(vec)}).")
        if vec.isna().any():
            raise ValueError(f"{arg_name!r} contains missing values.")
        return (np.asarray(vec, dtype=object), list(vec.categories))

    arr = np.asarray(vec, dtype=object).ravel()
    if arr.size != n_samples:
        raise ValueError(f"The number of bulk samples ({n_samples}) does not match length of {arg_name!r} ({arr.size}).")
    if pd.isna(arr).any():
        raise ValueError(f"{arg_name!r} contains missing values.")
    return (arr, None)


def _prepare_manova_response(
    abundance_mat: np.ndarray,
    basis_mat: np.ndarray,
    condition: np.ndarray,
    include_intercept: bool = False,
) -> dict[str, Any]:
    """Extract scale-invariant, label-independent full-rank MANOVA response basis U_cf."""
    ab = np.asarray(abundance_mat, dtype=np.float64)
    ok_s = np.all(np.isfinite(ab), axis=0)
    if int(np.sum(ok_s)) < 3:
        raise ValueError("Fewer than 3 finite bulk samples available for MANOVA.")

    ab_use = ab[:, ok_s]
    cond_raw = condition[ok_s]
    cond_codes, cond_levels = pd.factorize(cond_raw, sort=True)
    n_levels = len(cond_levels)
    if n_levels < 2:
        raise ValueError("Fewer than 2 biological condition groups remain among finite samples.")
    df_resid = int(np.sum(ok_s)) - n_levels
    if df_resid < 1:
        raise ValueError("No residual degrees of freedom available for MANOVA.")

    ab_c = ab_use - np.mean(ab_use, axis=1, keepdims=True)
    max_ab_c = float(np.max(np.abs(ab_c)))
    ref_scale = float(np.max(np.abs(ab_use)))
    eps = np.finfo(np.float64).eps
    if not np.isfinite(max_ab_c) or max_ab_c == 0.0 or max_ab_c <= 100.0 * eps * ref_scale:
        return {"constant": True, "ok_s": ok_s, "cond_codes": cond_codes, "n_levels": n_levels, "U_cf": None, "rk": 0}

    X_design = np.column_stack([np.ones(basis_mat.shape[0], dtype=np.float64), basis_mat])
    coefs, _, _, _ = linalg.lstsq(X_design, ab_c)
    cf = coefs.T if include_intercept else coefs[1:, :].T
    cf_c = cf - np.mean(cf, axis=0, keepdims=True)

    max_abs_cf = float(np.max(np.abs(cf_c)))
    if not np.isfinite(max_abs_cf) or max_abs_cf == 0.0 or max_abs_cf <= 100.0 * eps * max_ab_c:
        return {"constant": True, "ok_s": ok_s, "cond_codes": cond_codes, "n_levels": n_levels, "U_cf": None, "rk": 0}

    U, svals, _ = linalg.svd(cf_c / max_abs_cf, full_matrices=False)
    tol_sv = max(cf_c.shape) * eps * float(svals[0])
    rk = int(np.sum(svals > tol_sv))
    if rk < 1:
        return {"constant": True, "ok_s": ok_s, "cond_codes": cond_codes, "n_levels": n_levels, "U_cf": None, "rk": 0}
    if df_resid < rk:
        raise ValueError(
            f"Insufficient residual degrees of freedom ({df_resid}) for {rk} independent basis coefficient(s)."
        )
    return {
        "constant": False,
        "ok_s": ok_s,
        "cond_codes": cond_codes,
        "n_levels": n_levels,
        "U_cf": U[:, :rk],
        "rk": rk,
    }


def _eval_manova_from_U(U_cf: np.ndarray, cond_codes: np.ndarray, k: int) -> dict[str, float]:
    """Compute exact Pillai-trace MANOVA F-approximation directly from orthonormal centered U_cf."""
    n_obs, p = U_cf.shape
    df_h = float(k - 1)
    df_e = float(n_obs - k)
    s = float(min(p, k - 1))
    m = (abs(p - df_h) - 1.0) / 2.0
    n = (df_e - p - 1.0) / 2.0
    num_df = s * (2.0 * m + s + 1.0)
    den_df = s * (2.0 * n + s + 1.0)

    g_cnts = np.bincount(cond_codes, minlength=k).astype(np.float64)
    g_sums = np.zeros((k, p), dtype=np.float64)
    np.add.at(g_sums, cond_codes, U_cf)
    V = float(np.sum(np.sum(g_sums * g_sums, axis=1) / g_cnts))
    V = min(max(V, 0.0), s)

    if V >= s - 1e-12 * s:
        f_val = np.inf
        p_val = 0.0
    else:
        f_val = (den_df / num_df) * (V / (s - V))
        p_val = float(stats.f.sf(f_val, dfn=num_df, dfd=den_df))

    return {
        "Df": df_h,
        "Pillai": np.nan if p == 1 else V,
        "approx_F": f_val,
        "num_Df": num_df,
        "den_Df": den_df,
        "Pr(>F)": p_val,
    }


def manova_pro(
    result: MeDuSAResult,
    degree: int = 3,
    condition: Sequence[Any] | pd.Series | Mapping[str, Any] | None = None,
    n_perm: int = 0,
    perm_method: str = "sample",
    blocks: Sequence[Any] | pd.Series | Mapping[str, Any] | None = None,
    include_intercept: bool = False,
    seed: int = 42,
) -> pd.Series:
    """MANOVA-PRo: group comparison of cell-state abundances with calibrated permutations.

    Parameters
    ----------
    result : MeDuSAResult
        Output returned by :func:`medusa.medusa`.
    degree : int
        Polynomial degree (1D) or number of centered manifold basis modes (default 3).
    condition : sequence, pd.Series, or dict
        Group labels matching the columns of ``result.abundance``.
    n_perm : int
        Number of permutations (0 returns parametric MANOVA only; set e.g. 1000 for calibrated inference).
    perm_method : {"sample", "gene"}
        ``"sample"`` (default) permutes bulk sample labels (optionally within ``blocks``);
        ``"gene"`` runs exact-operator gene-matching permutations.
    blocks : sequence, pd.Series, or dict, optional
        Stratification factor restricting sample permutations within blocks (e.g., donors or batches).
    include_intercept : bool
        Include regression intercept in MANOVA (default False; tests shape/distribution differences).
    seed : int
        Random seed for deterministic permutations.
    """
    if perm_method not in {"sample", "gene"}:
        raise ValueError(f"Unsupported perm_method {perm_method!r}; choose 'sample' or 'gene'.")
    if not isinstance(result, MeDuSAResult):
        raise TypeError("Please pass a valid MeDuSAResult.")
    if condition is None:
        raise ValueError("Please provide 'condition' labels for each sample.")
    if not isinstance(n_perm, (int, np.integer)) or int(n_perm) < 0:
        raise ValueError("'n_perm' must be a non-negative integer.")
    n_perm = int(n_perm)

    ab_df = result.abundance
    sample_ids = list(ab_df.columns)
    cond_arr, _ = _align_sample_vector(condition, sample_ids, "condition")
    if len(np.unique(cond_arr)) < 2:
        raise ValueError("'condition' must contain at least 2 groups.")

    if blocks is not None:
        blk_arr, blk_cats = _align_sample_vector(blocks, sample_ids, "blocks")
    else:
        blk_arr, blk_cats = (None, None)

    basis_mat = _build_manova_basis(result, degree=degree)
    obs_prep = _prepare_manova_response(
        ab_df.to_numpy(dtype=np.float64), basis_mat, cond_arr, include_intercept=include_intercept
    )
    if obs_prep["constant"]:
        obs_stats = {"Df": np.nan, "Pillai": 0.0, "approx_F": 0.0, "num_Df": np.nan, "den_Df": np.nan, "Pr(>F)": 1.0}
    else:
        obs_stats = _eval_manova_from_U(obs_prep["U_cf"], obs_prep["cond_codes"], obs_prep["n_levels"])

    if n_perm <= 0:
        return pd.Series(obs_stats)

    perm_rng = _make_local_perm_rng(seed)

    def summarize_perm(perm_F: np.ndarray, obs_F_used: float, mode_label: str) -> pd.Series:
        is_valid = (~np.isnan(perm_F)) & (np.isfinite(perm_F) | (np.isinf(perm_F) & (perm_F > 0.0)))
        n_valid = int(np.sum(is_valid))
        n_fail = n_perm - n_valid
        perm_valid = perm_F[is_valid]
        obs_valid = (not np.isnan(obs_F_used)) and (np.isfinite(obs_F_used) or (np.isinf(obs_F_used) and obs_F_used > 0.0))

        if n_valid > 0 and obs_valid:
            if np.isinf(obs_F_used) and obs_F_used > 0.0:
                exceed = float(np.sum(np.isinf(perm_valid) & (perm_valid > 0.0)))
            else:
                tol_F = 1e-12 * max(1.0, abs(obs_F_used))
                exceed = float(np.sum(perm_valid >= obs_F_used - tol_F))
        else:
            exceed = np.nan

        if obs_valid and n_valid > 0 and (n_fail / float(n_perm)) <= 0.1:
            perm_pval = (1.0 + exceed) / (1.0 + n_valid)
        else:
            warnings.warn(
                f"manova_pro: {n_fail} / {n_perm} {mode_label} permutations failed (>10%); returning Perm_Pval = NaN.",
                RuntimeWarning,
            )
            perm_pval = np.nan

        out = dict(obs_stats)
        out.update(
            {
                "Obs_F_used": obs_F_used,
                "Perm_Pval": perm_pval,
                "Null_F_median": float(np.median(perm_valid)) if n_valid > 0 else np.nan,
                "Exceed_Count": exceed,
                "N_Perm_Req": float(n_perm),
                "N_Perm_Valid": float(n_valid),
                "N_Perm_Failed": float(n_fail),
            }
        )
        return pd.Series(out)

    # Mode 1: Sample-label permutation (default)
    if perm_method == "sample":
        obs_F_used = float(obs_stats["approx_F"])
        if obs_prep["constant"]:
            return summarize_perm(np.zeros(n_perm, dtype=np.float64), 0.0, "sample")

        U_cf = obs_prep["U_cf"]
        cond_codes = obs_prep["cond_codes"]
        k = obs_prep["n_levels"]
        n_s = cond_codes.size
        blk_groups = None
        if blk_arr is not None:
            blk_use = blk_arr[obs_prep["ok_s"]]
            if blk_cats is not None:
                blk_groups = [np.where(blk_use == lv)[0] for lv in blk_cats]
                blk_groups = [g for g in blk_groups if g.size > 0]
            else:
                blk_codes, blk_levels = pd.factorize(blk_use, sort=True)
                blk_groups = [np.where(blk_codes == c)[0] for c in range(len(blk_levels))]

        perm_F = np.full(n_perm, np.nan, dtype=np.float64)
        for b in range(n_perm):
            if blk_groups is None:
                c_perm = cond_codes[perm_rng(n_s)]
            else:
                idx_p = np.arange(n_s, dtype=np.int64)
                for g_idx in blk_groups:
                    if g_idx.size > 1:
                        idx_p[g_idx] = g_idx[perm_rng(g_idx.size)]
                c_perm = cond_codes[idx_p]
            perm_F[b] = _eval_manova_from_U(U_cf, c_perm, k)["approx_F"]
        return summarize_perm(perm_F, obs_F_used, "sample")

    # Mode 2: Exact-operator gene-matching permutation
    Y_df = result.exp_bulk
    Z_df = result.exp_cell
    X_df = result.covariates
    mi = result.model_info
    if Y_df.shape[0] == 0 or Z_df.shape[0] == 0 or "cell_state" not in mi:
        raise ValueError("MeDuSAResult lacks required fit metadata for gene permutation.")

    state_names = mi["state_names"]
    cell_state = mi["cell_state"]
    time_bin = None if result.time_bin is None else result.time_bin.to_numpy(dtype=np.float64)
    D_bin = mi["D_bin"]
    E_arr, _ = fast_group_means(Z_df.to_numpy(dtype=np.float64), cell_state, group_order=state_names)
    E_df = pd.DataFrame(E_arr, index=Z_df.index, columns=state_names)

    do_smooth = bool(mi.get("smooth", False))
    S_smooth = mi.get("smoother_mat")
    if do_smooth and S_smooth is None:
        sm_m = mi.get("smooth_method", "loess")
        if time_bin is None and sm_m == "loess":
            sm_m = "kernel"
        S_smooth = build_smoother_matrix(
            M=len(state_names),
            smooth_method=sm_m,
            neighbor=mi.get("neighbor", 5),
            span=mi.get("span", 0.35),
            time_bin=time_bin,
            D_bin=D_bin,
        )
    do_frac = bool(mi.get("fractional", False))
    nm = mi.get("norm_method", "truncate")
    zp = mi.get("zero_policy", "na")

    Y_arr = Y_df.to_numpy(dtype=np.float64)
    X_arr = X_df.to_numpy(dtype=np.float64)
    has_non_intercept_X = X_arr.shape[1] > 1
    if has_non_intercept_X:
        warnings.warn(
            "Gene permutation with non-intercept covariates X uses Freedman-Lane residual shuffling; "
            "for exact group-difference testing, prefer perm_method='sample'.",
            RuntimeWarning,
        )
        cn = np.linalg.norm(X_arr, axis=0)
        cn = np.where(cn == 0.0, 1.0, cn)
        Q_full, R_x, _ = linalg.qr(X_arr / cn[None, :], mode="economic", pivoting=True)
        diag_R = np.abs(np.diag(R_x[: min(X_arr.shape), : min(X_arr.shape)]))
        rk_x = int(np.sum(diag_R > 1e-10 * diag_R[0])) if (diag_R.size > 0 and diag_R[0] > 0.0) else 0
        Qx = Q_full[:, :rk_x]
        Y_hat_X = Qx @ (Qx.T @ Y_arr)
        Y_res_X = Y_arr - Y_hat_X

    model_name = mi.get("model", "lmm_gls")
    gw_name = mi.get("gene_weight", "none")
    db_name = mi.get("density_balance", "none")

    def eval_Y_F(Y_mat: np.ndarray) -> float:
        Y_cur = pd.DataFrame(Y_mat, index=Y_df.index, columns=Y_df.columns)
        try:
            if model_name == "lmm_gls":
                fit_p = decov_lmm_gls(
                    bulk=Y_cur,
                    exp_cell=Z_df,
                    exp_bin=E_df,
                    covariates=X_df,
                    cell_trajectory=mi.get("cell_trajectory"),
                    cell_state=cell_state,
                    car=bool(mi.get("car", False)),
                    phi=mi.get("phi_grid", (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)),
                    car_bw=float(mi.get("car_bw", 1.0)),
                    car_zero_diag=bool(mi.get("car_zero_diag", False)),
                    gene_weight=gw_name,
                    density_balance=db_name,
                    seed=int(mi.get("seed", 42)),
                )
            else:
                fit_p = decov_gp(
                    bulk=Y_cur,
                    exp_cell=Z_df,
                    exp_bin=E_df,
                    covariates=X_df,
                    cell_state=cell_state,
                    state_names=state_names,
                    D_bin=D_bin,
                    mode=model_name,
                    kernel=mi.get("kernel", "exp"),
                    deshrink=bool(mi.get("deshrink", False)),
                    ell_grid=mi.get("ell_grid", (0.06, 0.12, 0.22, 0.40)),
                    alpha_het_grid=mi.get("alpha_het_grid", (0.0, 0.05, 0.25, 1.0, 4.0)),
                    gene_weight=gw_name,
                    density_balance=db_name,
                )
            ab_p = fit_p["abundance"].to_numpy(dtype=np.float64)
            if do_smooth and S_smooth is not None:
                ab_p = smooth_abundance(ab_p, smoother_mat=S_smooth)
            if do_frac:
                ab_p = normalize_abundance(ab_p, method=nm, zero_policy=zp)
            prep = _prepare_manova_response(ab_p, basis_mat, cond_arr, include_intercept=include_intercept)
            if prep["constant"]:
                return 0.0
            return float(_eval_manova_from_U(prep["U_cf"], prep["cond_codes"], prep["n_levels"])["approx_F"])
        except Exception:
            return np.nan

    obs_F_used = eval_Y_F(Y_arr)
    perm_F = np.full(n_perm, np.nan, dtype=np.float64)
    for b in range(n_perm):
        idx_vec = perm_rng(Y_arr.shape[0])
        Y_perm = (Y_hat_X + Y_res_X[idx_vec, :]) if has_non_intercept_X else Y_arr[idx_vec, :]
        perm_F[b] = eval_Y_F(Y_perm)
    return summarize_perm(perm_F, obs_F_used, "gene")


def medusa_var_explain(
    result: MeDuSAResult,
    test: str = "rlrt",
    n_rlrt_sim: int = 2000,
    seed: int = 42,
) -> MeDuSAResult:
    """Estimate standardized reference variance explained (PVE) & finite-sample RLRT p-values."""
    if test not in {"rlrt", "lrt", "wald"}:
        raise ValueError(f"Unsupported test {test!r}; choose 'rlrt', 'lrt', or 'wald'.")
    if not isinstance(result, MeDuSAResult):
        raise TypeError("Please pass a valid MeDuSAResult.")
    if not isinstance(n_rlrt_sim, (int, np.integer)) or int(n_rlrt_sim) < 0:
        raise ValueError("'n_rlrt_sim' must be a non-negative integer.")
    n_rlrt_sim = int(n_rlrt_sim)
    if test == "rlrt" and n_rlrt_sim == 0:
        raise ValueError("test='rlrt' requires n_rlrt_sim > 0; use test='lrt' with n_rlrt_sim=0 for asymptotic LRT.")

    Y_raw = result.exp_bulk.to_numpy(dtype=np.float64)
    Z_raw = result.exp_cell.to_numpy(dtype=np.float64)
    X = reduce_full_rank_X(result.covariates.to_numpy(dtype=np.float64))
    eps = np.finfo(np.float64).eps

    def is_nonconst_col(v: np.ndarray) -> bool:
        if not np.all(np.isfinite(v)):
            return False
        vc = v - float(np.mean(v))
        s = float(np.std(vc, ddof=1))
        m = float(np.max(np.abs(v)))
        return bool(np.isfinite(s) and s > 0.0 and s > 100.0 * eps * max(m, 1e-300))

    def scale_cols_safe(M_mat: np.ndarray) -> np.ndarray:
        out = np.zeros_like(M_mat)
        for j in range(M_mat.shape[1]):
            vc = M_mat[:, j] - float(np.mean(M_mat[:, j]))
            out[:, j] = vc / float(np.std(vc, ddof=1))
        return out

    valid_cells = np.array([is_nonconst_col(Z_raw[:, j]) for j in range(Z_raw.shape[1])], dtype=bool)
    if not np.any(valid_cells):
        raise ValueError("No reference cell has non-zero expression variance across marker genes.")
    rancmp = scale_cols_safe(Z_raw[:, valid_cells])

    valid_bulks = np.array([is_nonconst_col(Y_raw[:, j]) for j in range(Y_raw.shape[1])], dtype=bool)
    Y = np.zeros_like(Y_raw)
    if np.any(valid_bulks):
        Y[:, valid_bulks] = scale_cols_safe(Y_raw[:, valid_bulks])

    cn_x = np.linalg.norm(X, axis=0)
    cn_x = np.where(cn_x == 0.0, 1.0, cn_x)
    Q_full, R_x, _ = linalg.qr(X / cn_x[None, :], mode="economic", pivoting=True)
    diag_R = np.abs(np.diag(R_x[: min(X.shape), : min(X.shape)]))
    rk_x = int(np.sum(diag_R > 1e-10 * diag_R[0])) if (diag_R.size > 0 and diag_R[0] > 0.0) else 0
    Qx = Q_full[:, :rk_x]
    res_ref_norm2 = float(np.sum((rancmp - Qx @ (Qx.T @ rancmp)) ** 2))
    raw_ref_norm2 = float(np.sum(rancmp * rancmp))
    ref_collinear_X = res_ref_norm2 <= 1e-12 * max(raw_ref_norm2, 1e-300)

    N_b = Y_raw.shape[1]
    if ref_collinear_X:
        var_exp = np.full(N_b, np.nan, dtype=np.float64)
        lrt_val = np.where(valid_bulks, 0.0, np.nan)
        pval_lrt_asymp = np.where(valid_bulks, 1.0, np.nan)
        pval_rlrt = np.where(valid_bulks, 1.0, np.nan) if n_rlrt_sim > 0 else np.full(N_b, np.nan)
        pval_lrt_use = pval_rlrt if n_rlrt_sim > 0 else pval_lrt_asymp
        wald_val = np.full(N_b, np.nan, dtype=np.float64)
        pval_wald = np.full(N_b, np.nan, dtype=np.float64)
        wald_ident = np.zeros(N_b, dtype=bool)
    else:
        A = (rancmp @ rancmp.T) / float(rancmp.shape[1])
        A = 0.5 * (A + A.T)
        eigvals, U = linalg.eigh(A)
        lam = np.maximum(eigvals, 0.0)

        Y_t = U.T @ Y
        X_t = U.T @ X
        res = spectral_var_explain(Y_t, X_t, lam, n_rlrt_sim=n_rlrt_sim, seed=int(seed))

        lrt_val = res["lrt"].astype(np.float64)
        pval_lrt_asymp = np.where(
            np.isfinite(lrt_val) & (lrt_val > 0.0),
            0.5 * stats.chi2.sf(np.where(lrt_val > 0.0, lrt_val, 0.0), df=1.0),
            np.where(np.isfinite(lrt_val), 1.0, np.nan),
        )
        pval_rlrt = res["pval_rlrt"].astype(np.float64) if n_rlrt_sim > 0 else np.full(N_b, np.nan)
        pval_lrt_use = pval_rlrt if n_rlrt_sim > 0 else pval_lrt_asymp
        wald_val = res["wald"].astype(np.float64)
        wald_ident = res["wald_identifiable"].astype(bool)
        pval_wald = np.where(
            np.isfinite(wald_val) & (wald_val > 0.0),
            0.5 * stats.chi2.sf(np.where(wald_val > 0.0, wald_val, 0.0), df=1.0),
            np.where(np.isfinite(wald_val), 1.0, np.nan),
        )
        var_exp = res["var_exp"].astype(np.float64)

        var_exp[~valid_bulks] = np.nan
        lrt_val[~valid_bulks] = np.nan
        pval_rlrt[~valid_bulks] = np.nan
        pval_lrt_use[~valid_bulks] = np.nan
        pval_lrt_asymp[~valid_bulks] = np.nan
        wald_val[~valid_bulks] = np.nan
        pval_wald[~valid_bulks] = np.nan
        wald_ident[~valid_bulks] = False

    s_names = list(result.exp_bulk.columns)
    result.var_explain = {
        "var_explain": pd.Series(var_exp, index=s_names),
        "lrt_var_explain": pd.Series(lrt_val, index=s_names),
        "pval_rlrt": pd.Series(pval_rlrt, index=s_names),
        "pval_lrt": pd.Series(pval_lrt_use, index=s_names),
        "pval_lrt_asymp": pd.Series(pval_lrt_asymp, index=s_names),
        "wald_var_explain": pd.Series(wald_val, index=s_names),
        "pval_wald_approx": pd.Series(pval_wald, index=s_names),
        "wald_identifiable": pd.Series(wald_ident, index=s_names),
        "model_scope": "standardized_unweighted_independent_cell_reference_PVE",
        "chi_var_explain": pd.Series(lrt_val if test in {"rlrt", "lrt"} else wald_val, index=s_names),
        "pval_var_explain": pd.Series(pval_lrt_use if test in {"rlrt", "lrt"} else pval_wald, index=s_names),
    }
    return result
