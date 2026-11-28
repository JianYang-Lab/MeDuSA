"""AnnData / Scanpy I/O utilities, bulk alignment, and fast group aggregations."""

from __future__ import annotations

import warnings
from typing import Any, Sequence

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def _slice_storage_matrix(
    raw: Any,
    row_pos: np.ndarray | None,
    col_pos: np.ndarray | None,
) -> Any:
    """Slice a dense, sparse, or HDF5-backed (cells x genes) matrix along one sorted axis first."""
    if sparse.issparse(raw) and raw.format == "coo":
        raw = sparse.csc_matrix(raw)

    is_csc = (
        getattr(raw, "format_str", None) == "csc"
        or sparse.isspmatrix_csc(raw)
        or isinstance(raw, sparse.csc_array)
    )

    if is_csc:
        if col_pos is not None:
            u_c, inv_c = np.unique(col_pos, return_inverse=True)
            mat = raw[:, u_c]
            if row_pos is not None:
                mat = mat[row_pos, :]
            if not np.array_equal(inv_c, np.arange(u_c.size)):
                mat = mat[:, inv_c]
            return mat
        if row_pos is not None:
            u_r, inv_r = np.unique(row_pos, return_inverse=True)
            mat = raw[u_r, :]
            if not np.array_equal(inv_r, np.arange(u_r.size)):
                mat = mat[inv_r, :]
            return mat
        return raw if (sparse.issparse(raw) or isinstance(raw, np.ndarray)) else raw[:, :]

    if row_pos is not None:
        u_r, inv_r = np.unique(row_pos, return_inverse=True)
        mat = raw[u_r, :]
        if col_pos is not None:
            mat = mat[:, col_pos]
        if not np.array_equal(inv_r, np.arange(u_r.size)):
            mat = mat[inv_r, :]
        return mat
    if col_pos is not None:
        u_c, inv_c = np.unique(col_pos, return_inverse=True)
        mat = raw[:, u_c]
        if not np.array_equal(inv_c, np.arange(u_c.size)):
            mat = mat[:, inv_c]
        return mat
    return raw if (sparse.issparse(raw) or isinstance(raw, np.ndarray)) else raw[:, :]


def get_expr_matrix(
    adata: ad.AnnData,
    layer: str | None = None,
    features: Sequence[str] | None = None,
    cells: Sequence[str] | None = None,
    as_dense: bool = False,
) -> tuple[np.ndarray | sparse.csc_matrix, list[str], list[str]]:
    """Extract a (genes x cells) float64 expression matrix from an AnnData object.

    Handles dense arrays, CSR/CSC/COO sparse matrices and sparse arrays,
    ``adata.layers[layer]``, and backed HDF5 AnnData objects (and views) by
    reading only the requested rows or columns in sorted storage order.
    """
    if not isinstance(adata, ad.AnnData):
        raise TypeError("'adata' must be an anndata.AnnData object.")

    obs_names = adata.obs_names.astype(str)
    var_names = adata.var_names.astype(str)

    if obs_names.duplicated().any():
        raise ValueError("'adata.obs_names' contains duplicate cell IDs.")
    if var_names.duplicated().any():
        raise ValueError("'adata.var_names' contains duplicate gene names.")

    if cells is None:
        row_pos: np.ndarray | None = None
        cell_list = obs_names.tolist()
    else:
        obs_pos = pd.Index(obs_names).get_indexer(pd.Index([str(c) for c in cells]))
        if np.any(obs_pos < 0):
            missing = [str(c) for c, pos in zip(cells, obs_pos) if pos < 0]
            raise ValueError(f"Requested cell IDs missing from adata.obs_names (e.g. {missing[0]!r}).")
        row_pos = obs_pos
        cell_list = [str(c) for c in cells]

    if features is None:
        col_pos: np.ndarray | None = None
        gene_list = var_names.tolist()
    else:
        var_pos = pd.Index(var_names).get_indexer(pd.Index([str(g) for g in features]))
        if np.any(var_pos < 0):
            missing = [str(g) for g, pos in zip(features, var_pos) if pos < 0]
            raise ValueError(f"Requested genes missing from adata.var_names (e.g. {missing[0]!r}).")
        col_pos = var_pos
        gene_list = [str(g) for g in features]

    if adata.is_view and adata.isbacked:
        src = adata._adata_ref
        base_rows = np.atleast_1d(np.arange(src.n_obs, dtype=np.int64)[adata._oidx])
        base_cols = np.atleast_1d(np.arange(src.n_vars, dtype=np.int64)[adata._vidx])
        row_pos = base_rows if row_pos is None else base_rows[row_pos]
        col_pos = base_cols if col_pos is None else base_cols[col_pos]
    else:
        src = adata

    if layer is None:
        raw = src.X
    else:
        if layer not in src.layers:
            raise KeyError(f"Layer {layer!r} not found in adata.layers (available: {list(src.layers.keys())}).")
        raw = src.layers[layer]

    mat = _slice_storage_matrix(raw, row_pos, col_pos)

    # Convert cells x genes -> canonical genes x cells float64 csc_matrix or C-contiguous ndarray
    if sparse.issparse(mat):
        mat_gc = sparse.csc_matrix(mat.T, dtype=np.float64)
        mat_gc.sum_duplicates()
        mat_gc.eliminate_zeros()
        if as_dense:
            mat_gc = mat_gc.toarray()
    else:
        mat_gc = np.asarray(mat, dtype=np.float64).T
        if not mat_gc.flags["C_CONTIGUOUS"]:
            mat_gc = np.ascontiguousarray(mat_gc)

    return (mat_gc, gene_list, cell_list)


def normalize_counts_to_log1p_cp10k(
    cnt_full_gc: np.ndarray | sparse.spmatrix,
    all_genes: Sequence[str],
    select_genes: Sequence[str],
) -> sparse.csc_matrix:
    """Compute full-library log1p(CP10K) before subsetting to select_genes."""
    if sparse.issparse(cnt_full_gc):
        cnt_csc = sparse.csc_matrix(cnt_full_gc, dtype=np.float64)
        cnt_csc.sum_duplicates()
        cnt_csc.eliminate_zeros()
        if cnt_csc.nnz > 0:
            if not np.all(np.isfinite(cnt_csc.data)):
                raise ValueError("Reference expression matrix contains non-finite values.")
            if float(np.min(cnt_csc.data)) < 0.0:
                raise ValueError("Reference counts for marker selection must be non-negative.")
        lib = np.asarray(cnt_csc.sum(axis=0)).ravel()
    else:
        arr = np.asarray(cnt_full_gc, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise ValueError("Reference expression matrix contains non-finite values.")
        if arr.size > 0 and float(np.min(arr)) < 0.0:
            raise ValueError("Reference counts for marker selection must be non-negative.")
        lib = np.sum(arr, axis=0)
        cnt_csc = sparse.csc_matrix(arr)

    scale = np.where(lib > 0.0, 1e4 / np.maximum(lib, 1e-300), 0.0)
    gene_pos = pd.Index(all_genes).get_indexer(pd.Index(select_genes))
    if np.any(gene_pos < 0):
        raise ValueError("Selected genes missing from full gene index.")

    sub = sparse.csc_matrix(cnt_csc[gene_pos, :], dtype=np.float64)
    sub.sum_duplicates()
    sub.eliminate_zeros()
    # Multiply column j by scale[j], then apply log1p to nonzero entries
    if sub.nnz > 0:
        col_counts = np.diff(sub.indptr)
        sub.data *= np.repeat(scale, col_counts)
        np.log1p(sub.data, out=sub.data)
    return sub


def fast_group_means(
    mat_gc: np.ndarray | sparse.spmatrix,
    groups: Sequence[str],
    group_order: Sequence[str] | None = None,
) -> tuple[np.ndarray, list[str]]:
    """Compute column group means for dense or sparse (genes x cells) matrices."""
    grp_arr = np.asarray([str(g) for g in groups], dtype=object)
    if group_order is None:
        _, first_idx = np.unique(grp_arr, return_index=True)
        order = [str(grp_arr[i]) for i in np.sort(first_idx)]
    else:
        order = [str(g) for g in group_order]

    g_to_idx = {g: i for i, g in enumerate(order)}
    n_groups = len(order)
    n_cells = grp_arr.size

    mapped = np.array([g_to_idx.get(g, -1) for g in grp_arr], dtype=np.int64)
    valid = mapped >= 0
    rows = np.where(valid)[0]
    cols = mapped[valid]
    counts = np.bincount(cols, minlength=n_groups).astype(np.float64)
    if np.any(counts == 0.0):
        empty = [order[i] for i in range(n_groups) if counts[i] == 0.0]
        raise ValueError(f"Empty cell-state group(s) encountered: {empty[:3]}.")

    indicator = sparse.csc_matrix(
        (np.ones(rows.size, dtype=np.float64), (rows, cols)),
        shape=(n_cells, n_groups),
    )
    if sparse.issparse(mat_gc):
        sums = (mat_gc @ indicator).toarray()
    else:
        sums = np.asarray(mat_gc, dtype=np.float64) @ indicator
    means = sums / counts[None, :]
    return (np.asarray(means, dtype=np.float64), order)


def prepare_bulk(
    bulk: pd.DataFrame | ad.AnnData,
    bulk_layer: str | None = None,
) -> pd.DataFrame:
    """Validate and standardize bulk RNA-seq input to a (genes x samples) float64 DataFrame."""
    if isinstance(bulk, ad.AnnData):
        mat_gc, genes, samples = get_expr_matrix(bulk, layer=bulk_layer, as_dense=True)
        df = pd.DataFrame(mat_gc, index=genes, columns=samples, dtype=np.float64)
    elif isinstance(bulk, pd.DataFrame):
        df = bulk.copy()
        df.index = df.index.astype(str)
        df.columns = df.columns.astype(str)
        df = df.astype(np.float64)
    else:
        raise TypeError("'bulk' must be a pandas DataFrame (genes x samples) or AnnData (samples x genes).")

    if df.shape[0] == 0:
        raise ValueError("'bulk' expression matrix has 0 genes (rows).")
    if df.shape[1] == 0:
        raise ValueError("'bulk' expression matrix has 0 samples (columns).")
    if df.index.duplicated().any():
        raise ValueError("'bulk' contains duplicate gene names.")
    vals = df.to_numpy(dtype=np.float64)
    if not np.all(np.isfinite(vals)):
        raise ValueError("'bulk' contains non-finite (NaN/Inf) entries.")
    if df.columns.duplicated().any():
        warnings.warn("Duplicate sample names detected in 'bulk'; making them unique.", RuntimeWarning)
        used = set(df.columns)
        seen: set[str] = set()
        next_idx: dict[str, int] = {}
        new_cols = []
        for c in df.columns:
            if c not in seen:
                seen.add(c)
                new_cols.append(c)
            else:
                k = next_idx.get(c, 1)
                while f"{c}.{k}" in used:
                    k += 1
                cand = f"{c}.{k}"
                next_idx[c] = k + 1
                used.add(cand)
                seen.add(cand)
                new_cols.append(cand)
        df.columns = new_cols
    return df


def align_focal_coords(
    coords: np.ndarray | pd.DataFrame | None,
    adata: ad.AnnData,
    focal_cells: Sequence[str],
    obsm_key: str | None = None,
) -> tuple[np.ndarray, list[str]]:
    """Safely extract and align multi-dimensional coordinates to focal_cells."""
    focal_list = [str(c) for c in focal_cells]
    obs_names = adata.obs_names.astype(str)

    if obsm_key is not None:
        if coords is not None:
            raise ValueError("Specify either 'coords' or 'obsm_key', not both.")
        if obsm_key not in adata.obsm:
            raise KeyError(f"obsm_key {obsm_key!r} not found in adata.obsm (available: {list(adata.obsm.keys())}).")
        raw = adata.obsm[obsm_key]
        if isinstance(raw, pd.DataFrame):
            coords = raw
        else:
            pos = pd.Index(obs_names).get_indexer(pd.Index(focal_list))
            if np.any(pos < 0):
                raise ValueError("Focal cell IDs missing from adata.obs_names.")
            if sparse.issparse(raw):
                cm = raw[pos, :].toarray().astype(np.float64, copy=False)
            else:
                cm = np.asarray(raw[pos], dtype=np.float64)
            if cm.ndim == 1:
                cm = cm[:, None]
            if not np.all(np.isfinite(cm)):
                raise ValueError("'coords' contains non-finite values.")
            col_names = [f"{obsm_key}_{i + 1}" for i in range(cm.shape[1])]
            return (cm, col_names)

    if isinstance(coords, pd.DataFrame):
        if coords.index.isna().any():
            raise ValueError("'coords' index contains missing values.")
        c_df = coords.copy(deep=False)
        c_df.index = c_df.index.astype(str)
        if c_df.index.duplicated().any():
            raise ValueError("'coords' contains duplicate cell index names.")
        missing = [c for c in focal_list if c not in c_df.index]
        if missing:
            raise ValueError("Named 'coords' is missing focal cell IDs (refusing unsafe positional fallback).")
        cm = c_df.loc[focal_list].to_numpy(dtype=np.float64)
        col_names = [str(c) for c in c_df.columns]
    else:
        arr = np.asarray(coords, dtype=np.float64)
        if arr.ndim == 1:
            arr = arr[:, None]
        if arr.ndim != 2:
            raise ValueError("'coords' must be a 2D array (cells x dims).")
        if arr.shape[0] == len(focal_list):
            cm = arr
        elif arr.shape[0] == adata.n_obs:
            pos = pd.Index(obs_names).get_indexer(pd.Index(focal_list))
            cm = arr[pos, :]
        else:
            raise ValueError("'coords' row count must match focal cells or total cells in 'adata'.")
        col_names = [f"dim{i + 1}" for i in range(cm.shape[1])]

    if not np.all(np.isfinite(cm)):
        raise ValueError("'coords' contains non-finite values.")
    return (cm, col_names)
