"""Gene weighting, PSD state kernels, Woodbury CAR, distances, smoothing, and normalization."""

from __future__ import annotations

import warnings
from typing import Any

import numpy as np
from scipy import linalg
from scipy.spatial.distance import cdist, pdist, squareform


def reduce_full_rank_X(X: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    """Reduce a fixed-effect design matrix to an exact full-rank subset via pivoted QR."""
    X = np.asarray(X, dtype=np.float64)
    if X.ndim == 1:
        X = X[:, None]
    if X.shape[1] <= 1:
        if not np.all(np.isfinite(X)):
            raise ValueError("Fixed-effect covariate matrix contains non-finite values.")
        return X
    if not np.all(np.isfinite(X)):
        raise ValueError("Fixed-effect covariate matrix contains non-finite values.")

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
    r = int(np.sum(diag_R > tol * diag_R[0]))
    if r <= 0:
        raise ValueError("Fixed-effect covariate matrix has zero numerical rank.")
    keep_idx = np.sort(perm[:r])
    return X[:, keep_idx]


def compute_gene_weights(
    exp_bin: np.ndarray,
    gene_weight: str = "sqrt",
) -> np.ndarray:
    """Compute linearity-preserving working gene heteroscedasticity weights."""
    if gene_weight not in {"sqrt", "none", "mean", "sd"}:
        raise ValueError(f"Unsupported gene_weight: {gene_weight!r}.")
    exp_bin = np.asarray(exp_bin, dtype=np.float64)
    G = exp_bin.shape[0]
    if gene_weight == "none":
        return np.ones(G, dtype=np.float64)

    g_mean = np.mean(exp_bin, axis=1)
    pos_mean = np.maximum(g_mean, 0.0)
    c0_m = max(float(np.median(pos_mean)), 0.0) * 0.1 + 1e-6

    if gene_weight == "sqrt":
        w = 1.0 / np.sqrt(pos_mean + c0_m)
    elif gene_weight == "mean":
        w = 1.0 / (pos_mean + c0_m)
    else:
        if exp_bin.shape[1] < 2:
            warnings.warn("gene_weight='sd' requires >= 2 states; falling back to 'sqrt'.", RuntimeWarning)
            w = 1.0 / np.sqrt(pos_mean + c0_m)
        else:
            g_sd = np.std(exp_bin, axis=1, ddof=1)
            g_sd = np.where(np.isfinite(g_sd), g_sd, 0.0)
            c0_sd = max(float(np.median(g_sd)), 0.0) * 0.1 + 1e-6
            w = 1.0 / (np.maximum(g_sd, 0.0) + c0_sd)

    if not np.all(np.isfinite(w)) or np.any(w <= 0.0):
        raise ValueError("Computed non-finite or non-positive gene weights.")
    return w / float(np.mean(w))


def compute_cell_density_scale(
    cell_state: np.ndarray,
    density_balance: str = "none",
) -> np.ndarray | None:
    """Compute per-cell inverse-density scaling factor sqrt(w_c) on covariance scale."""
    if density_balance not in {"none", "sqrt", "inverse"}:
        raise ValueError(f"Unsupported density_balance: {density_balance!r}.")
    if density_balance == "none":
        return None
    cell_state = np.asarray(cell_state)
    c_n = cell_state.size
    _, inv, counts = np.unique(cell_state, return_inverse=True, return_counts=True)
    bc = counts[inv].astype(np.float64)
    w = (1.0 / np.sqrt(bc)) if density_balance == "sqrt" else (1.0 / bc)
    w = w / float(np.sum(w)) * c_n
    return np.sqrt(w)


def make_kernel_matrix(
    D_bin: np.ndarray,
    ell: float,
    kernel: str = "exp",
    min_eig_jitter: float = 0.0,
) -> tuple[np.ndarray, bool, float]:
    """Build validated PSD state kernel matrix from normalized distance matrix D_bin.

    Returns ``(K, projected, min_eig_raw)``.
    """
    if kernel not in {"exp", "matern32", "rbf", "diffusion"}:
        raise ValueError(f"Unsupported kernel: {kernel!r}.")
    if not np.isfinite(ell) or ell <= 0.0:
        raise ValueError("Kernel lengthscale 'ell' must be strictly positive.")

    D_bin = np.asarray(D_bin, dtype=np.float64)
    M = D_bin.shape[0]
    if M == 1:
        return (np.ones((1, 1), dtype=np.float64), False, 1.0)

    if kernel == "diffusion":
        pos_d = D_bin[D_bin > 0.0]
        if pos_d.size == 0:
            return (np.ones((M, M), dtype=np.float64), False, 0.0)
        bw = max(float(np.median(pos_d)), 1e-4)
        W = np.exp(-D_bin / bw)
        np.fill_diagonal(W, 0.0)
        deg = np.sum(W, axis=1)
        inv_sqrt_d = np.where(deg > 1e-12, 1.0 / np.sqrt(np.maximum(deg, 1e-12)), 0.0)
        L_sym = np.eye(M, dtype=np.float64) - W * np.outer(inv_sqrt_d, inv_sqrt_d)
        L_sym = 0.5 * (L_sym + L_sym.T)
        eigvals, eigvecs = linalg.eigh(L_sym)
        lam_L = np.maximum(eigvals, 0.0)
        t_diff = ell * 5.0
        exp_lam = np.exp(-t_diff * lam_L)
        K = (eigvecs * exp_lam[None, :]) @ eigvecs.T
        K = 0.5 * (K + K.T)
        d_k = np.sqrt(np.maximum(np.diag(K), 1e-12))
        K = K / np.outer(d_k, d_k)
        K = 0.5 * (K + K.T)
        return (K, False, float(np.min(exp_lam)))

    r = D_bin / max(ell, 1e-6)
    if kernel == "exp":
        K = np.exp(-r)
    elif kernel == "matern32":
        s3 = np.sqrt(3.0) * r
        K = (1.0 + s3) * np.exp(-s3)
    else:
        K = np.exp(-0.5 * (r * r))
    K = 0.5 * (K + K.T)

    eigvals, eigvecs = linalg.eigh(K)
    lam_max = float(np.max(eigvals))
    lam_min = float(np.min(eigvals))
    projected = False
    if lam_min < 0.0:
        if lam_min < -1e-7 * max(lam_max, 1.0):
            warnings.warn(
                f"Distance matrix produced an indefinite '{kernel}' kernel at ell={ell:.4g} "
                f"(min eig = {lam_min:.4g}); projecting onto PSD cone (consider kernel='diffusion').",
                RuntimeWarning,
            )
            projected = True
        lam_clip = np.maximum(eigvals, 0.0)
        K = (eigvecs * lam_clip[None, :]) @ eigvecs.T
        K = 0.5 * (K + K.T)
        d_k = np.sqrt(np.maximum(np.diag(K), 1e-12))
        K = K / np.outer(d_k, d_k)
        K = 0.5 * (K + K.T)

    if min_eig_jitter > 0.0:
        K = (1.0 - min_eig_jitter) * K + min_eig_jitter * np.eye(M, dtype=np.float64)
        K = 0.5 * (K + K.T)
    return (K, projected, lam_min)


def build_kernel_lowrank(
    t_vec: np.ndarray,
    ell: float = 1.0,
    zero_diag: bool = False,
    r_max: int = 60,
    tol: float = 1e-12,
    diag_tol: float = 1e-3,
) -> dict[str, Any]:
    """Adaptive low-rank Chebyshev-Nystrom factorization of 1D RBF CAR kernel."""
    t_vec = np.asarray(t_vec, dtype=np.float64).ravel()
    c_n = t_vec.size
    t_min = float(np.min(t_vec))
    t_max = float(np.max(t_vec))
    if t_max - t_min < 1e-12:
        Q = np.ones((c_n, 1), dtype=np.float64)
        h = np.ones(c_n, dtype=np.float64)
        d_full = np.full(c_n, float(c_n), dtype=np.float64)
        return {
            "exact_dense": False,
            "Q": Q,
            "d_base": np.maximum(d_full - h, 1e-8) if zero_diag else d_full,
            "diag_shift": h if zero_diag else np.zeros(c_n, dtype=np.float64),
            "max_diag_err": 0.0,
        }

    def try_rank(r_try: int) -> tuple[np.ndarray, np.ndarray, float]:
        r = min(int(r_try), c_n)
        k_idx = np.arange(1, r + 1, dtype=np.float64)
        knots = 0.5 * (t_min + t_max) + 0.5 * (t_max - t_min) * np.cos((2.0 * k_idx - 1.0) * np.pi / (2.0 * r))
        D_cm = t_vec[:, None] - knots[None, :]
        K_cm = np.exp(-0.5 * (D_cm / ell) ** 2)
        D_mm = knots[:, None] - knots[None, :]
        K_mm = np.exp(-0.5 * (D_mm / ell) ** 2)
        eigvals, eigvecs = linalg.eigh(0.5 * (K_mm + K_mm.T))
        keep = eigvals > tol * max(float(np.max(eigvals)), 1e-15)
        Q = K_cm @ (eigvecs[:, keep] * (1.0 / np.sqrt(eigvals[keep]))[None, :])
        h = np.sum(Q * Q, axis=1)
        max_err = float(np.max(np.abs(1.0 - h)))
        return (Q, h, max_err)

    Q, h, max_err = try_rank(r_max)
    if max_err > diag_tol and c_n > r_max:
        for r_next in (120, 240):
            if r_next > r_max:
                Q, h, max_err = try_rank(min(r_next, c_n))
                if max_err <= diag_tol:
                    break

    if max_err > diag_tol and c_n <= 1500:
        D_cc = t_vec[:, None] - t_vec[None, :]
        W = np.exp(-0.5 * (D_cc / ell) ** 2)
        if zero_diag:
            np.fill_diagonal(W, 0.0)
        return {"exact_dense": True, "W": W, "d_vec": np.sum(W, axis=1), "max_diag_err": 0.0}

    if max_err > diag_tol:
        warnings.warn(
            f"Chebyshev-Nystrom CAR approximation at car_bw={ell:.4g} has max diagonal error "
            f"{max_err:.3g} (consider larger car_bw).",
            RuntimeWarning,
        )

    d_full = Q @ np.sum(Q, axis=0)
    if zero_diag:
        return {"exact_dense": False, "Q": Q, "d_base": d_full - h, "diag_shift": h, "max_diag_err": max_err}
    return {
        "exact_dense": False,
        "Q": Q,
        "d_base": d_full,
        "diag_shift": np.zeros(c_n, dtype=np.float64),
        "max_diag_err": max_err,
    }


def compute_A_car_woodbury(
    Z: np.ndarray,
    lr: dict[str, Any],
    phi: float,
    cell_scale: np.ndarray | None = None,
) -> np.ndarray | None:
    """Compute A(phi) = (1/c) Z (D - phi W)^-1 Z^T via exact dense or Woodbury identity."""
    c_n = Z.shape[1]
    Z_use = Z * cell_scale[None, :] if cell_scale is not None else Z

    if lr.get("exact_dense", False):
        Prec = np.diag(lr["d_vec"]) - phi * lr["W"]
        Prec = 0.5 * (Prec + Prec.T)
        try:
            L = linalg.cholesky(Prec, lower=True)
        except linalg.LinAlgError:
            return None
        tmp = linalg.solve_triangular(L, Z_use.T, lower=True)
        A = (tmp.T @ tmp) / float(c_n)
        return 0.5 * (A + A.T)

    d_eff = lr["d_base"] + phi * lr["diag_shift"]
    if not np.all(np.isfinite(d_eff)) or np.any(d_eff <= 1e-10):
        return None
    inv_d = 1.0 / d_eff
    Z_sqrt = Z_use * np.sqrt(inv_d)[None, :]
    A_diag = Z_sqrt @ Z_sqrt.T
    if abs(phi) < 1e-12:
        A = A_diag / float(c_n)
        return 0.5 * (A + A.T)

    Q = lr["Q"]
    invD_Q = Q * inv_d[:, None]
    M_mat = np.eye(Q.shape[1], dtype=np.float64) - phi * (Q.T @ invD_Q)
    M_sym = 0.5 * (M_mat + M_mat.T)
    eigvals = linalg.eigvalsh(M_sym)
    if float(np.min(eigvals)) <= 1e-10 * max(float(np.max(eigvals)), 1.0):
        return None
    Z_invD_Q = Z_use @ invD_Q
    R_mat = linalg.solve(M_sym, Z_invD_Q.T, assume_a="pos")
    A = (A_diag + phi * (Z_invD_Q @ R_mat)) / float(c_n)
    return 0.5 * (A + A.T)


def validate_dist_matrix(dist_matrix: Any, state_names: list[str]) -> np.ndarray:
    """Validate and align a user-supplied symmetric state distance matrix."""
    import pandas as pd

    if isinstance(dist_matrix, pd.DataFrame):
        if dist_matrix.shape[0] != dist_matrix.shape[1]:
            raise ValueError("'dist_matrix' must be a square matrix.")
        dm = dist_matrix.copy(deep=False)
        dm.index = dm.index.astype(str)
        dm.columns = dm.columns.astype(str)
        if dm.index.duplicated().any() or dm.columns.duplicated().any():
            raise ValueError("'dist_matrix' contains duplicate row or column names.")
        missing = [s for s in state_names if s not in dm.index or s not in dm.columns]
        if missing:
            raise ValueError("'dist_matrix' index/columns must contain all focal state names.")
        D = dm.loc[state_names, state_names].to_numpy(dtype=np.float64)
    else:
        D = np.asarray(dist_matrix, dtype=np.float64)
        if D.ndim != 2 or D.shape[0] != D.shape[1]:
            raise ValueError("'dist_matrix' must be a square 2D matrix.")
        if D.shape[0] != len(state_names):
            raise ValueError("Unnamed 'dist_matrix' dimensions must match the number of states.")

    if not np.all(np.isfinite(D)):
        raise ValueError("'dist_matrix' contains non-finite (NaN/Inf) entries.")
    if np.any(D < -1e-12):
        raise ValueError("'dist_matrix' contains negative distances.")
    d_scale = max(float(np.max(D)), 1.0)
    if float(np.max(np.abs(D - D.T))) > 1e-6 * d_scale:
        raise ValueError("'dist_matrix' must be symmetric.")
    if float(np.max(np.abs(np.diag(D)))) > 1e-8 * d_scale:
        raise ValueError("'dist_matrix' must have zero diagonal.")
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return np.maximum(D, 0.0)


def compute_state_distances(
    state_coords: np.ndarray,
    metric: str = "euclidean",
    k_nn: int = 6,
) -> np.ndarray:
    """Compute Euclidean or geodesic (kNN shortest-path with MST bridging) state distances."""
    if metric not in {"euclidean", "geodesic"}:
        raise ValueError(f"Unsupported dist_metric: {metric!r}.")
    state_coords = np.asarray(state_coords, dtype=np.float64)
    if state_coords.ndim == 1:
        state_coords = state_coords[:, None]
    M = state_coords.shape[0]
    D_euc = squareform(pdist(state_coords, metric="euclidean")) if M > 1 else np.zeros((M, M), dtype=np.float64)
    if metric == "euclidean" or M <= 3:
        return D_euc

    k_use = min(max(2, int(k_nn)), M - 1)
    D_graph = np.full((M, M), np.inf, dtype=np.float64)
    np.fill_diagonal(D_graph, 0.0)
    idx_all = np.arange(M)
    for i in range(M):
        others = idx_all[idx_all != i]
        order = np.lexsort((others, D_euc[i, others]))
        nbrs = others[order[:k_use]]
        D_graph[i, nbrs] = D_euc[i, nbrs]
        D_graph[nbrs, i] = D_euc[nbrs, i]

    for k in range(M):
        D_graph = np.minimum(D_graph, D_graph[:, k : k + 1] + D_graph[k : k + 1, :])

    comp = np.zeros(M, dtype=np.int64)
    cid = 0
    for i in range(M):
        if comp[i] == 0:
            cid += 1
            comp[np.isfinite(D_graph[i])] = cid

    if np.any(~np.isfinite(D_graph)):
        warnings.warn(
            f"Geodesic kNN graph (k={k_use}) has {cid} disconnected components; "
            "bridging with minimum Euclidean inter-component MST edges.",
            RuntimeWarning,
        )
        while np.unique(comp).size > 1:
            c1 = np.unique(comp)[0]
            in_c1 = np.where(comp == c1)[0]
            out_c1 = np.where(comp != c1)[0]
            sub_d = D_euc[np.ix_(in_c1, out_c1)]
            flat_best = int(np.argmin(sub_d))
            r_b, c_b = divmod(flat_best, out_c1.size)
            u, v = in_c1[r_b], out_c1[c_b]
            D_graph[u, v] = D_graph[v, u] = D_euc[u, v]
            c_merge = comp[v]
            comp[comp == c_merge] = c1
        for k in range(M):
            D_graph = np.minimum(D_graph, D_graph[:, k : k + 1] + D_graph[k : k + 1, :])

    D_graph = 0.5 * (D_graph + D_graph.T)
    np.fill_diagonal(D_graph, 0.0)
    return D_graph


def _loess_vertex_fit(
    x: np.ndarray, v: float, q: int, span: float
) -> tuple[np.ndarray, np.ndarray] | None:
    """Local degree-2 tricube fit value and slope weights at kd-tree vertex v."""
    M = x.size
    dist = np.abs(x - v)
    h = float(np.partition(dist, q - 1)[q - 1]) if span <= 1.0 else float(np.max(dist)) * np.sqrt(span)
    if h <= 0.0:
        return None
    u = dist / h
    w = np.where(u < 1.0, (1.0 - u ** 3) ** 3, 0.0)
    nz = np.where(w > 0.0)[0]
    if nz.size == 0:
        return None
    dx = (x[nz] - v) / h
    sw = np.sqrt(w[nz])
    A = np.column_stack([np.ones(nz.size, dtype=np.float64), dx, dx * dx])
    Aw = A * sw[:, None]
    P = linalg.pinv(Aw, rtol=1e-10)
    rw = np.zeros(M, dtype=np.float64)
    dw = np.zeros(M, dtype=np.float64)
    rw[nz] = P[0, :] * sw
    dw[nz] = (P[1, :] / h) * sw
    return (rw, dw)


def build_loess_smoother_matrix(time_bin: np.ndarray, span: float = 0.35, cell: float = 0.2) -> np.ndarray | None:
    """Build exact 1D degree-2 tricube LOESS smoother matrix S (M x M) matching R stats::loess."""
    x = np.asarray(time_bin, dtype=np.float64).ravel()
    M = x.size
    if M < 5 or np.unique(x).size < 4:
        return None
    if not np.isfinite(span) or span <= 0.0:
        return None

    q = max(1, min(M, int(np.floor(span * M))))
    fc = int(np.floor(M * min(span, 1.0) * cell))
    diam = float(np.ptp(x))
    x_min = float(np.min(x)) - 0.005 * diam
    x_max = float(np.max(x)) + 0.005 * diam

    x_sorted = np.sort(x)
    leaves: list[tuple[float, float]] = []
    stack = [(0, M - 1, x_min, x_max)]
    while stack:
        lo, hi, blo, bhi = stack.pop()
        if (hi - lo + 1) > fc and (bhi - blo) > 0.0:
            m = (lo + hi) // 2
            xi = float(x_sorted[m])
            if xi <= blo or xi >= bhi:
                leaves.append((blo, bhi))
                continue
            stack.append((m + 1, hi, xi, bhi))
            stack.append((lo, m, blo, xi))
        else:
            leaves.append((blo, bhi))

    verts = sorted({v for a, b in leaves for v in (a, b)})
    v_to_idx = {v: i for i, v in enumerate(verts)}
    V_val = np.zeros((len(verts), M), dtype=np.float64)
    V_slp = np.zeros((len(verts), M), dtype=np.float64)
    for idx_v, v in enumerate(verts):
        fit_v = _loess_vertex_fit(x, v, q, span)
        if fit_v is None:
            return None
        V_val[idx_v], V_slp[idx_v] = fit_v

    leaves.sort()
    edges = np.array([a for a, _ in leaves] + [leaves[-1][1]], dtype=np.float64)
    leaf_idx = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(leaves) - 1)
    S = np.zeros((M, M), dtype=np.float64)
    for i in range(M):
        a, b = leaves[leaf_idx[i]]
        ia, ib = v_to_idx[a], v_to_idx[b]
        h_ab = b - a
        t = (x[i] - a) / h_ab
        t2 = t * t
        t3 = t2 * t
        h00 = 2.0 * t3 - 3.0 * t2 + 1.0
        h10 = t3 - 2.0 * t2 + t
        h01 = -2.0 * t3 + 3.0 * t2
        h11 = t3 - t2
        S[i] = h00 * V_val[ia] + h10 * h_ab * V_slp[ia] + h01 * V_val[ib] + h11 * h_ab * V_slp[ib]

    if not np.all(np.isfinite(S)):
        return None
    return S


def build_smoother_matrix(
    M: int,
    smooth_method: str = "loess",
    neighbor: int = 5,
    span: float = 0.35,
    time_bin: np.ndarray | None = None,
    D_bin: np.ndarray | None = None,
) -> np.ndarray:
    """Build explicit linear smoother matrix S (M x M) for loess, kernel, or neighbor smoothing."""
    if smooth_method not in {"loess", "neighbor", "kernel"}:
        raise ValueError(f"Unsupported smooth_method: {smooth_method!r}.")
    if M <= 1:
        return np.eye(M, dtype=np.float64)

    method_use = smooth_method
    if method_use == "loess":
        if time_bin is not None and len(time_bin) == M and M >= 5:
            S = build_loess_smoother_matrix(np.asarray(time_bin, dtype=np.float64), span=span)
            if S is not None:
                return S
        method_use = "kernel"

    if method_use == "kernel":
        if D_bin is None:
            if time_bin is not None:
                tb = np.asarray(time_bin, dtype=np.float64)[:, None]
                d0 = squareform(pdist(tb))
                D_use = d0 / max(float(np.max(d0)), 1e-12)
            else:
                pts = (np.arange(1, M + 1, dtype=np.float64) / M)[:, None]
                D_use = squareform(pdist(pts))
        else:
            D_use = np.asarray(D_bin, dtype=np.float64)
        bw = max(span * 0.35, 1e-4)
        W = np.exp(-0.5 * (D_use / bw) ** 2)
        return W / np.sum(W, axis=1, keepdims=True)

    num = max(1, min(int(neighbor), max(1, int(round(M * 0.2)))))
    W = np.zeros((M, M), dtype=np.float64)
    idx_all = np.arange(M)
    for i in range(M):
        if D_bin is not None:
            d_row = np.asarray(D_bin, dtype=np.float64)[i]
        elif time_bin is not None:
            tb = np.asarray(time_bin, dtype=np.float64)
            d_row = np.abs(tb[i] - tb)
        else:
            d_row = np.abs(idx_all - i).astype(np.float64)
        nbrs = np.lexsort((idx_all, d_row))[:num]
        W[i, nbrs] = 1.0 / float(nbrs.size)
    return W


def smooth_abundance(
    abundance: np.ndarray,
    smooth_method: str = "loess",
    neighbor: int = 5,
    span: float = 0.35,
    time_bin: np.ndarray | None = None,
    D_bin: np.ndarray | None = None,
    smoother_mat: np.ndarray | None = None,
) -> np.ndarray:
    """Smooth estimated cell-state abundances via explicit linear smoother matrix."""
    ab = np.asarray(abundance, dtype=np.float64)
    M, N = ab.shape
    if M <= 1 or N == 0:
        return ab.copy()

    S_mat = (
        smoother_mat
        if smoother_mat is not None
        else build_smoother_matrix(
            M, smooth_method=smooth_method, neighbor=neighbor, span=span, time_bin=time_bin, D_bin=D_bin
        )
    )
    res = np.full((M, N), np.nan, dtype=np.float64)
    for j in range(N):
        yj = ab[:, j]
        fin = np.isfinite(yj)
        if np.all(fin):
            res[:, j] = S_mat @ yj
        elif np.any(fin):
            bad_rows = np.sum(np.abs(S_mat[:, ~fin]) > 0.0, axis=1) > 0
            yj_zero = np.where(fin, yj, 0.0)
            out_j = S_mat @ yj_zero
            out_j[bad_rows] = np.nan
            res[:, j] = out_j
    return res


def normalize_abundance(
    abundance: np.ndarray,
    method: str = "truncate",
    zero_policy: str = "na",
) -> np.ndarray:
    """Normalize cell-state abundances to fractions in [0, 1] summing to 1."""
    if method not in {"truncate", "shift_neg", "orig"}:
        raise ValueError(f"Unsupported norm_method: {method!r}.")
    if zero_policy not in {"na", "uniform", "zero"}:
        raise ValueError(f"Unsupported zero_policy: {zero_policy!r}.")

    ab = np.asarray(abundance, dtype=np.float64)
    M, N = ab.shape
    res = np.full((M, N), np.nan, dtype=np.float64)

    def fill_zero() -> np.ndarray:
        if zero_policy == "na":
            return np.full(M, np.nan, dtype=np.float64)
        if zero_policy == "uniform":
            return np.full(M, 1.0 / M, dtype=np.float64)
        return np.zeros(M, dtype=np.float64)

    for j in range(N):
        x = ab[:, j]
        if not np.all(np.isfinite(x)):
            continue
        if float(np.max(np.abs(x))) == 0.0:
            res[:, j] = fill_zero()
            continue
        if method == "truncate":
            v = np.maximum(x, 0.0)
            v_max = float(np.max(v))
            if v_max > 0.0:
                v_s = v / v_max
                res[:, j] = v_s / float(np.sum(v_s))
            else:
                res[:, j] = fill_zero()
        elif method == "shift_neg":
            mn = float(np.min(x))
            v = (x - mn) if mn < 0.0 else x
            v_max = float(np.max(v))
            if v_max > 0.0:
                v_s = v / v_max
                res[:, j] = v_s / float(np.sum(v_s))
            else:
                res[:, j] = fill_zero()
        else:
            v = x + abs(float(np.min(x)))
            v_max = float(np.max(v))
            if v_max > 0.0:
                v_s = v / v_max
                res[:, j] = v_s / float(np.sum(v_s))
            else:
                res[:, j] = fill_zero()
    return res
