"""Trajectory- and manifold-informative marker gene selection via Scanpy & natural splines."""

from __future__ import annotations

import warnings
from typing import Sequence

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import linalg, sparse, stats
from sklearn.cluster import KMeans

from .anndata_io import (
    align_focal_coords,
    fast_group_means,
    get_expr_matrix,
    normalize_counts_to_log1p_cp10k,
    prepare_bulk,
)


def partition_cell_trajectory(xy: Sequence[float] | np.ndarray, nbins: int) -> np.ndarray:
    """Partition a 1D trajectory into cell-state bins matching R's ``cut(XY, breaks = nbins)``."""
    arr = np.asarray(xy, dtype=np.float64).ravel()
    nb = max(1, int(nbins))
    if nb == 1 or np.unique(arr).size <= 1:
        return np.full(arr.size, "bin1", dtype=object)

    lo = float(np.min(arr))
    hi = float(np.max(arr))
    dx = hi - lo
    breaks = np.linspace(lo, hi, nb + 1)
    breaks[0] = lo - dx / 1000.0
    breaks[-1] = hi + dx / 1000.0
    # Right-closed intervals (b_k, b_{k+1}] with include_lowest=True
    idx = np.searchsorted(breaks, arr, side="left")
    idx = np.clip(idx, 1, nb)
    return np.array([f"bin{i}" for i in idx], dtype=object)


def _natural_cubic_spline_basis(x: np.ndarray, interior_knots: np.ndarray) -> np.ndarray:
    """Construct unit-invariant natural cubic spline basis matching R's ``splines::ns()`` column space."""
    x = np.asarray(x, dtype=np.float64).ravel()
    b_lo = float(np.min(x))
    b_hi = float(np.max(x))
    span = b_hi - b_lo
    if not (span > 0.0):
        return np.zeros((x.size, 1), dtype=np.float64)
    xs = (x - b_lo) / span
    knots = np.sort(np.asarray(interior_knots, dtype=np.float64).ravel())
    ks = (knots - b_lo) / span
    all_k = np.concatenate([[0.0], ks, [1.0]])
    K = all_k.size
    if K <= 2:
        return (xs - float(np.mean(xs)))[:, None]

    # Exact truncated-power natural cubic spline basis on [0, 1] (Hastie-Tibshirani-Friedman Eq. 5.4)
    def d_func(t: np.ndarray, k_val: float, k_last: float) -> np.ndarray:
        return (np.maximum(t - k_val, 0.0) ** 3 - np.maximum(t - k_last, 0.0) ** 3) / (k_last - k_val)

    d_last = d_func(xs, all_k[-2], all_k[-1])
    cols = [xs]
    for j in range(K - 2):
        cols.append(d_func(xs, all_k[j], all_k[-1]) - d_last)
    return np.column_stack(cols)


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment preserving NaNs."""
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    n = int(np.sum(ok))
    if n == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv, kind="mergesort")
    ranked = pv[order]
    adj = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(n, dtype=np.float64)
    res[order] = adj
    out[ok] = res
    return out


def _mk_wilcox_scanpy(
    cnt_full_gc: np.ndarray | sparse.spmatrix,
    all_genes: list[str],
    common_genes: list[str],
    cell_state_bin: np.ndarray,
    gene_number: int = 200,
    traj: np.ndarray | None = None,
) -> tuple[dict[str, list[str]], np.ndarray]:
    """Scanpy-native Wilcoxon rank-sum marker selection per trajectory/manifold bin."""
    bins = np.asarray([str(b) for b in cell_state_bin], dtype=object)

    # Merge tiny bins (<= 20 cells) with nearest large bin if 1D trajectory available
    u_bins, counts = np.unique(bins, return_counts=True)
    small_bins = [str(u) for u, c in zip(u_bins, counts) if c <= 20]
    large_bins = [str(u) for u, c in zip(u_bins, counts) if c > 20]
    if small_bins and len(large_bins) >= 2 and traj is not None and len(traj) == bins.size:
        med_map = {str(u): float(np.median(traj[bins == u])) for u in u_bins}
        for sb in small_bins:
            nearest = min(large_bins, key=lambda lb: abs(med_map[lb] - med_map[sb]))
            bins[bins == sb] = nearest

    u_bins, counts = np.unique(bins, return_counts=True)
    bin_names = [str(u) for u, c in zip(u_bins, counts) if c > 3]
    if len(bin_names) < 2:
        raise ValueError("Fewer than 2 valid cell-state bins (>3 cells) for marker selection.")
    gene_number_bin = max(1, int(round(gene_number / len(bin_names))))

    # Full-library log1p(CP10K) BEFORE subsetting to common_genes
    log_mat_gc = normalize_counts_to_log1p_cp10k(cnt_full_gc, all_genes, common_genes)

    # Keep ALL focal cells in the reference pool (including surviving <=3-cell bins)
    # and test only eligible (>3-cell) bins, adjusting raw p-values by len(common_genes).
    expr_gene_mask = np.asarray((log_mat_gc > 0).sum(axis=1)).ravel() > 0
    if not np.any(expr_gene_mask):
        raise ValueError("No expressed common genes found in focal cells for Wilcoxon marker selection.")
    expr_genes = [common_genes[i] for i in np.where(expr_gene_mask)[0]]
    log_sub_cg = sparse.csr_matrix(log_mat_gc[expr_gene_mask, :].T, dtype=np.float64)
    log_sub_cg.sum_duplicates()
    log_sub_cg.eliminate_zeros()
    n_cells = bins.size
    obs_tmp = pd.DataFrame(
        {"_medusa_bin": pd.Categorical(bins)},
        index=pd.Index([f"c{i}" for i in range(n_cells)], dtype=str),
    )
    var_tmp = pd.DataFrame(index=pd.Index(expr_genes, dtype=str))
    ad_tmp = ad.AnnData(X=log_sub_cg, obs=obs_tmp, var=var_tmp)
    ad_tmp.uns["log1p"] = {"base": None}

    sc.tl.rank_genes_groups(
        ad_tmp,
        groupby="_medusa_bin",
        groups=bin_names,
        reference="rest",
        method="wilcoxon",
        tie_correct=True,
        pts=False,
        use_raw=False,
    )

    # Compute exact Seurat-equivalent mean.fxn log2FC: log2((mean(expm1(x1)) + 1) / (mean(expm1(x2)) + 1))
    lin_sub_gc = sparse.csc_matrix(log_sub_cg.T, dtype=np.float64)
    lin_sub_gc.sum_duplicates()
    if lin_sub_gc.nnz > 0:
        np.expm1(lin_sub_gc.data, out=lin_sub_gc.data)
    total_lin_sum = np.asarray(lin_sub_gc.sum(axis=1)).ravel()
    total_nnz = np.asarray((lin_sub_gc > 0).sum(axis=1)).ravel()

    mk_all: dict[str, list[str]] = {}
    gene_to_row = {g: i for i, g in enumerate(common_genes)}
    expr_to_row = {g: i for i, g in enumerate(expr_genes)}
    n_common = float(len(common_genes))

    for fb in bin_names:
        df_rgg = sc.get.rank_genes_groups_df(ad_tmp, group=fb)
        pvals_raw = df_rgg["pvals"].to_numpy(dtype=np.float64)
        pvals_bonf = np.minimum(1.0, pvals_raw * n_common)
        sig_mask = np.isfinite(pvals_bonf) & (pvals_bonf < 0.01)
        if not np.any(sig_mask):
            mk_all[fb] = []
            continue
        df_rgg = df_rgg.loc[sig_mask]

        in_mask = bins == fb
        n_in = int(np.sum(in_mask))
        n_out = n_cells - n_in
        if n_in == 0 or n_out == 0:
            mk_all[fb] = []
            continue

        cand_names = df_rgg["names"].astype(str).tolist()
        cand_rows = np.array([expr_to_row[g] for g in cand_names], dtype=np.int64)
        sub_in = lin_sub_gc[cand_rows, :][:, in_mask]

        nnz_in = np.asarray((sub_in > 0).sum(axis=1)).ravel()
        pct_in = np.round(nnz_in / float(n_in), 3)
        pct_out = np.round((total_nnz[cand_rows] - nnz_in) / float(n_out), 3)
        sum_in = np.asarray(sub_in.sum(axis=1)).ravel()
        mean_in = sum_in / float(n_in)
        mean_out = np.maximum(total_lin_sum[cand_rows] - sum_in, 0.0) / float(n_out)
        lfc = np.log2(1.0 + mean_in) - np.log2(1.0 + mean_out)

        pass_mask = (np.maximum(pct_in, pct_out) >= 0.1) & (lfc >= 0.25)
        if not np.any(pass_mask):
            mk_all[fb] = []
            continue
        passed_names = [cand_names[i] for i in np.where(pass_mask)[0]]
        passed_lfc = lfc[pass_mask]
        order = np.argsort(-passed_lfc, kind="mergesort")
        mk_all[fb] = [passed_names[i] for i in order]

    all_cand = list(dict.fromkeys(g for gl in mk_all.values() for g in gl))
    if not all_cand:
        raise ValueError("No significant marker genes found (pvals_adj < 0.01). Try supplying 'marker_genes' manually.")

    cand_rows_all = np.array([gene_to_row[g] for g in all_cand], dtype=np.int64)
    exp_mean, _ = fast_group_means(log_mat_gc[cand_rows_all, :], bins, group_order=bin_names)
    peak_idx = np.argmax(exp_mean, axis=1)
    peak_bin = {all_cand[i]: bin_names[int(peak_idx[i])] for i in range(len(all_cand))}

    mk_out: dict[str, list[str]] = {}
    for fb in bin_names:
        cand = mk_all[fb]
        if not cand:
            mk_out[fb] = []
            continue
        peak_spec = [g for g in cand if peak_bin[g] == fb]
        if len(peak_spec) >= gene_number_bin:
            mk_out[fb] = peak_spec[:gene_number_bin]
        elif peak_spec:
            extras = [g for g in cand if g not in set(peak_spec)]
            mk_out[fb] = (peak_spec + extras)[:gene_number_bin]
        else:
            mk_out[fb] = cand[:gene_number_bin]

    return (mk_out, bins)


def _mk_spline(
    cnt_full_gc: np.ndarray | sparse.spmatrix,
    all_genes: list[str],
    common_genes: list[str],
    cell_state_bin: np.ndarray,
    traj: np.ndarray,
    k: int = 10,
    gene_number: int = 200,
) -> dict[str, list[str]]:
    """Fast chunked natural cubic spline F-test marker selection with BH FDR."""
    gene_pos = pd.Index(all_genes).get_indexer(pd.Index(common_genes))
    cnt_sub = cnt_full_gc[gene_pos, :]
    n_cells = cnt_sub.shape[1]
    if sparse.issparse(cnt_sub):
        det_rate = np.asarray((cnt_sub > 0).sum(axis=1)).ravel() / float(n_cells)
    else:
        det_rate = np.sum(cnt_sub > 0, axis=1) / float(n_cells)

    elig_idx = np.where(det_rate > 0.1)[0]
    if elig_idx.size < 10:
        elig_idx = np.where(det_rate > 0.02)[0]
    if elig_idx.size == 0:
        raise ValueError("No eligible expressed marker genes found.")
    eligible_genes = [common_genes[i] for i in elig_idx]

    space = np.asarray(traj, dtype=np.float64).ravel()
    uniq_t = np.unique(space)
    if uniq_t.size < 3:
        raise ValueError("At least 3 distinct trajectory values are required for spline marker selection.")

    expr_mat = normalize_counts_to_log1p_cp10k(cnt_full_gc, all_genes, eligible_genes)
    max_df = min(int(k) - 1, uniq_t.size - 1, n_cells - 2)
    if max_df >= 2:
        n_int = max_df - 1
        if n_int > 0:
            probs = np.arange(1, n_int + 1, dtype=np.float64) / float(n_int + 1)
            qs = np.unique(np.quantile(space, probs))
            qs = qs[(qs > float(np.min(space))) & (qs < float(np.max(space)))]
            if qs.size < n_int:
                u_int = uniq_t[(uniq_t > float(np.min(space))) & (uniq_t < float(np.max(space)))]
                if u_int.size <= n_int:
                    qs = u_int
                else:
                    idx_k = np.unique(np.rint(np.linspace(1.0, float(u_int.size), n_int + 2)[1:-1]).astype(int) - 1)
                    qs = u_int[idx_k]
        else:
            qs = np.empty(0, dtype=np.float64)
        B = np.column_stack([np.ones(n_cells, dtype=np.float64), _natural_cubic_spline_basis(space, qs)])
    else:
        B = np.column_stack([np.ones(n_cells, dtype=np.float64), space - float(np.mean(space))])

    cn_b = np.linalg.norm(B, axis=0)
    B_eq = B.copy()
    nz_b = cn_b > 0.0
    if np.any(nz_b):
        B_eq[:, nz_b] = B[:, nz_b] / cn_b[nz_b]
    Q_full, R_b, _ = linalg.qr(B_eq, mode="economic", pivoting=True)
    diag_R = np.abs(np.diag(R_b[: min(B.shape), : min(B.shape)]))
    r_eff = int(np.sum(diag_R > 1e-10 * diag_R[0])) if (diag_R.size > 0 and diag_R[0] > 0.0) else 0
    if r_eff <= 1 or n_cells <= r_eff:
        raise ValueError("Insufficient trajectory variation or cell count for spline F-test.")
    Q = Q_full[:, :r_eff]
    df1 = r_eff - 1
    df2 = n_cells - r_eff

    n_g = len(eligible_genes)
    F_stat = np.zeros(n_g, dtype=np.float64)
    pvals = np.ones(n_g, dtype=np.float64)
    chunk_size = 512
    for st in range(0, n_g, chunk_size):
        en = min(n_g, st + chunk_size)
        Y_blk = expr_mat[st:en, :].toarray()
        Y_c = Y_blk - np.mean(Y_blk, axis=1, keepdims=True)
        tss = np.sum(Y_c * Y_c, axis=1)
        YQ = Y_blk @ Q
        resid = Y_blk - YQ @ Q.T
        rss = np.sum(resid * resid, axis=1)
        ess = np.maximum(tss - rss, 0.0)
        rss_ok = (tss > 1e-12) & (rss > 1e-14 * tss)
        f_blk = np.where(rss_ok, (ess / df1) / np.where(rss_ok, rss / df2, 1.0), np.where((tss > 1e-12) & (ess > 0.0), np.inf, 0.0))
        p_blk = np.where(np.isfinite(f_blk), stats.f.sf(f_blk, dfn=df1, dfd=df2), 0.0)
        F_stat[st:en] = f_blk
        pvals[st:en] = p_blk

    p_adj = _bh_adjust(pvals)
    exp_mean, u_bins = fast_group_means(expr_mat, cell_state_bin)
    max_bin = [u_bins[int(i)] for i in np.argmax(exp_mean, axis=1)]

    info = pd.DataFrame(
        {"bin": max_bin, "stat": F_stat, "p_val_adj": p_adj},
        index=eligible_genes,
    )
    info = info[info["p_val_adj"].notna() & (info["p_val_adj"] < 0.01)]
    gene_number_bin = max(1, int(round(gene_number / len(u_bins))))
    mk: dict[str, list[str]] = {}
    for fb in u_bins:
        sub = info[info["bin"] == fb].sort_values("stat", ascending=False)
        mk[fb] = sub.index[:gene_number_bin].tolist()
    return mk


def mk_balance(
    cnt_full_gc: np.ndarray | sparse.spmatrix,
    all_genes: list[str],
    bulk: pd.DataFrame,
    mk: dict[str, list[str]],
    cell_state_bin: np.ndarray,
) -> list[str]:
    """Balance selected markers across bins and filter extreme >99th-percentile outliers."""
    mk_all = list(dict.fromkeys(g for gl in mk.values() for g in gl))
    if not mk_all:
        raise ValueError("No significant marker genes passed selection.")

    gene_pos = pd.Index(all_genes).get_indexer(pd.Index(mk_all))
    ref_mat = cnt_full_gc[gene_pos, :]
    exp_mean, _ = fast_group_means(ref_mat, cell_state_bin)
    ref_max = np.max(exp_mean, axis=1)
    bulk_max = np.max(bulk.loc[mk_all].to_numpy(dtype=np.float64), axis=1)

    q_ref = float(np.nanquantile(ref_max, 0.99))
    q_bulk = float(np.nanquantile(bulk_max, 0.99))
    keep_mask = (ref_max <= q_ref) & (bulk_max <= q_bulk)
    keep_g = [mk_all[i] for i in np.where(keep_mask)[0]]
    if len(keep_g) < 10:
        keep_g = mk_all
    keep_set = set(keep_g)

    mk_clean = {b: [g for g in gl if g in keep_set] for b, gl in mk.items()}
    non_empty_lens = [len(v) for v in mk_clean.values() if len(v) > 0]
    if not non_empty_lens:
        return keep_g
    quota = max(1, int(round(float(np.mean(non_empty_lens)) * 1.5)))
    return list(dict.fromkeys(g for v in mk_clean.values() for g in v[:quota]))


def medusa_marker(
    adata: ad.AnnData,
    bulk: pd.DataFrame | ad.AnnData,
    gene_number: int = 200,
    nbins: int = 10,
    k: int = 10,
    method: str = "wilcox",
    layer: str | None = None,
    bulk_layer: str | None = None,
    trajectory_col: str = "cell_trajectory",
    coords: np.ndarray | pd.DataFrame | None = None,
    obsm_key: str | None = None,
    state_col: str | None = None,
    cells: Sequence[str] | None = None,
    seed: int = 42,
) -> list[str]:
    """Select trajectory- or manifold-informative marker genes from an AnnData reference.

    Parameters
    ----------
    adata : anndata.AnnData
        Reference single-cell AnnData (subset to focal cells or pass ``cells``).
    bulk : pd.DataFrame or anndata.AnnData
        Bulk RNA-seq matrix (genes x samples as DataFrame, or samples x genes as AnnData).
    gene_number : int
        Target total number of signature genes (default 200).
    nbins : int
        Number of trajectory or coordinate bins for marker discovery (default 10).
    k : int
        Spline basis dimension for ``method="spline"`` (default 10).
    method : {"wilcox", "spline"}
        ``"wilcox"`` uses Scanpy's Wilcoxon rank-sum test (default);
        ``"spline"`` uses a fast vectorized natural cubic spline F-test.
    cells : sequence of str, optional
        Optional focal cell IDs to select from ``adata`` without creating a backed AnnData view.
    """
    if method not in {"wilcox", "spline"}:
        raise ValueError(f"Unsupported marker method {method!r}; choose 'wilcox' or 'spline'.")

    bulk_df = prepare_bulk(bulk, bulk_layer=bulk_layer)
    cnt_full_gc, all_genes, avail_cells = get_expr_matrix(adata, layer=layer, cells=cells, as_dense=False)
    if len(avail_cells) < 4:
        raise ValueError("Fewer than 4 focal cells available in 'adata'.")

    resolved_traj: np.ndarray | None = None
    coords_mat: np.ndarray | None = None
    if coords is not None or obsm_key is not None:
        coords_mat, _ = align_focal_coords(coords, adata, avail_cells, obsm_key=obsm_key)
        if coords_mat.shape[1] == 1:
            resolved_traj = coords_mat[:, 0].astype(np.float64)
    elif trajectory_col in adata.obs.columns:
        t_ser = adata.obs.loc[avail_cells, trajectory_col]
        if isinstance(t_ser.dtype, pd.CategoricalDtype):
            raise TypeError(f"{trajectory_col!r} must be numeric, not categorical.")
        resolved_traj = t_ser.to_numpy(dtype=np.float64)
        if not np.all(np.isfinite(resolved_traj)):
            raise ValueError(f"Non-finite values in {trajectory_col!r}.")

    if state_col is not None:
        if state_col not in adata.obs.columns:
            raise KeyError(f"Specified state_col {state_col!r} not found in adata.obs.")
        st_ser = adata.obs.loc[avail_cells, state_col]
        if st_ser.isna().any():
            raise ValueError("NaN values found in 'state_col'.")
        cell_state_bin = st_ser.astype(str).to_numpy()
    elif coords_mat is not None:
        if coords_mat.shape[1] == 1:
            cell_state_bin = partition_cell_trajectory(resolved_traj, nbins)
        else:
            sds_c = np.std(coords_mat, axis=0, ddof=1)
            keep_ax = np.isfinite(sds_c) & (sds_c > 1e-12)
            if not np.any(keep_ax):
                raise ValueError("All coordinate axes have zero variance.")
            cm_use = coords_mat[:, keep_ax]
            cm_sc = (cm_use - np.mean(cm_use, axis=0)) / np.std(cm_use, axis=0, ddof=1)
            n_uniq = np.unique(cm_sc, axis=0).shape[0]
            n_cl = min(int(nbins), max(2, len(avail_cells) // 10), n_uniq)
            if n_cl < 2:
                raise ValueError("Too few distinct manifold coordinates for marker clustering.")
            km = KMeans(n_clusters=n_cl, n_init=5, max_iter=50, random_state=int(seed))
            labels = km.fit_predict(cm_sc) + 1
            cell_state_bin = np.array([f"bin{lab}" for lab in labels], dtype=object)
    else:
        if resolved_traj is None:
            raise KeyError(f"Missing {trajectory_col!r} in adata.obs (and neither coords/obsm_key nor state_col was given).")
        cell_state_bin = partition_cell_trajectory(resolved_traj, nbins)

    bulk_gene_set = set(bulk_df.index)
    common_genes = [g for g in all_genes if g in bulk_gene_set]
    if not common_genes:
        raise ValueError("No common genes found between 'adata' and 'bulk'.")

    merged_bins = cell_state_bin
    if method == "wilcox":
        mk_list, merged_bins = _mk_wilcox_scanpy(
            cnt_full_gc, all_genes, common_genes, cell_state_bin, gene_number=gene_number, traj=resolved_traj
        )
    else:
        if resolved_traj is None:
            warnings.warn("'spline' marker selection requires a 1D trajectory; falling back to 'wilcox'.", RuntimeWarning)
            mk_list, merged_bins = _mk_wilcox_scanpy(
                cnt_full_gc, all_genes, common_genes, cell_state_bin, gene_number=gene_number, traj=None
            )
        else:
            mk_list = _mk_spline(
                cnt_full_gc, all_genes, common_genes, cell_state_bin, traj=resolved_traj, k=k, gene_number=gene_number
            )

    return mk_balance(cnt_full_gc, all_genes, bulk_df, mk_list, merged_bins)
