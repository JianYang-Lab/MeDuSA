"""Exact Error-Contrast Spectral 1D Profiled REML, FWL-GLS, GP-BLUP, and Spectral RLRT.

Numerical parity port of ``src/spectral_reml.cpp`` in MeDuSA v2.0.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import linalg, stats


@dataclass
class ErrorContrastSpace:
    """Orthonormal error-contrast eigenbasis for a candidate covariance matrix."""

    Q_perp: np.ndarray
    W: np.ndarray
    mu: np.ndarray
    QW: np.ndarray
    n: int
    rank_X: int
    d: int
    scale_A: float
    true_mean_lam: float
    logdet_XtX: float
    valid: bool


def build_error_contrast_space(X_t: np.ndarray, lam_in: np.ndarray) -> ErrorContrastSpace:
    """Build exact orthonormal error-contrast eigenbasis once per candidate covariance A."""
    X_t = np.asarray(X_t, dtype=np.float64)
    lam_in = np.asarray(lam_in, dtype=np.float64).ravel()
    n = X_t.shape[0]

    empty = ErrorContrastSpace(
        Q_perp=np.empty((0, 0), dtype=np.float64),
        W=np.empty((0, 0), dtype=np.float64),
        mu=np.empty(0, dtype=np.float64),
        QW=np.empty((0, 0), dtype=np.float64),
        n=n,
        rank_X=0,
        d=0,
        scale_A=1.0,
        true_mean_lam=0.0,
        logdet_XtX=0.0,
        valid=False,
    )

    if n < 2 or lam_in.size != n:
        return empty
    if not (np.all(np.isfinite(lam_in)) and np.all(np.isfinite(X_t))):
        return empty

    max_lam = float(np.max(lam_in))
    min_lam = float(np.min(lam_in))
    neg_tol = -1e-6 * max_lam if max_lam > 0.0 else 0.0
    if min_lam < neg_tol:
        raise ValueError("Random-effect covariance eigenvalues contain materially negative entries.")

    lam_pos = np.maximum(lam_in, 0.0)
    true_mean_lam = float(np.mean(lam_pos))
    scale_A = true_mean_lam if (true_mean_lam > 0.0 and np.isfinite(true_mean_lam)) else 1.0
    lam_s = lam_pos / scale_A if (true_mean_lam > 0.0 and np.isfinite(true_mean_lam)) else np.zeros(n, dtype=np.float64)

    p = X_t.shape[1]
    if p == 0:
        rank_X = 0
        d = n
        Q_perp = np.eye(n, dtype=np.float64)
        logdet_XtX = 0.0
    else:
        col_norms = np.linalg.norm(X_t, axis=0)
        X_eq = np.zeros_like(X_t)
        nz = (col_norms > 0.0) & np.isfinite(col_norms)
        if np.any(nz):
            X_eq[:, nz] = X_t[:, nz] / col_norms[nz]
        Q_full, R, perm = linalg.qr(X_eq, mode="full", pivoting=True)
        k_min = min(n, p)
        diag_R = np.abs(np.diag(R[:k_min, :k_min]))
        if diag_R.size > 0 and diag_R[0] > 0.0:
            r = int(np.sum(diag_R > 1e-10 * diag_R[0]))
        else:
            r = 0
        rank_X = r
        d = n - r
        if d <= 0:
            return empty
        Q_perp = Q_full[:, r:]
        if r > 0:
            log_scale_sum = 0.0
            for k in range(r):
                cn = col_norms[perm[k]]
                if cn > 0.0:
                    log_scale_sum += float(np.log(cn))
            logdet_XtX = 2.0 * (float(np.sum(np.log(diag_R[:r]))) + log_scale_sum)
        else:
            logdet_XtX = 0.0

    scaled_Q = Q_perp * lam_s[:, None]
    K_perp = Q_perp.T @ scaled_Q
    K_perp = 0.5 * (K_perp + K_perp.T)
    eigvals, eigvecs = linalg.eigh(K_perp)
    mu = np.maximum(eigvals, 0.0)
    QW = Q_perp @ eigvecs

    return ErrorContrastSpace(
        Q_perp=Q_perp,
        W=eigvecs,
        mu=mu,
        QW=QW,
        n=n,
        rank_X=rank_X,
        d=d,
        scale_A=scale_A,
        true_mean_lam=true_mean_lam,
        logdet_XtX=logdet_XtX,
        valid=True,
    )


def _eval_nll_h2(
    h2: float,
    z2: np.ndarray,
    mu: np.ndarray,
    d_dbl: float,
    logdet_XtX: float,
) -> tuple[float, float, bool]:
    v = (1.0 - h2) + h2 * mu
    if np.any(v <= 0.0):
        return (np.inf, 0.0, False)
    logdet_K = float(np.sum(np.log(v)))
    quad = float(np.sum(z2 / v))
    if not (quad > 0.0) or not np.isfinite(quad) or not np.isfinite(logdet_K):
        return (np.inf, 0.0, False)
    s_tot = quad / d_dbl
    nll = 0.5 * (logdet_K + d_dbl * (1.0 + float(np.log(s_tot))) + logdet_XtX)
    if not np.isfinite(nll):
        return (np.inf, 0.0, False)
    return (nll, s_tot, True)


def _eta_to_ab(eta: float) -> tuple[float, float]:
    if eta >= 0.0:
        e_neg = float(np.exp(-eta))
        inv_denom = 1.0 / (1.0 + e_neg)
        return (e_neg * inv_denom, inv_denom)
    e_pos = float(np.exp(eta))
    inv_denom = 1.0 / (1.0 + e_pos)
    return (inv_denom, e_pos * inv_denom)


def _eval_nll_eta(
    eta: float,
    z2: np.ndarray,
    mu: np.ndarray,
    d_dbl: float,
    logdet_XtX: float,
) -> tuple[float, float, bool]:
    a, b = _eta_to_ab(eta)
    v = a + b * mu
    if np.any(v <= 0.0):
        return (np.inf, 0.0, False)
    logdet_K = float(np.sum(np.log(v)))
    quad = float(np.sum(z2 / v))
    if not (quad > 0.0) or not np.isfinite(quad) or not np.isfinite(logdet_K):
        return (np.inf, 0.0, False)
    s_tot = quad / d_dbl
    nll = 0.5 * (logdet_K + d_dbl * (1.0 + float(np.log(s_tot))) + logdet_XtX)
    if not np.isfinite(nll):
        return (np.inf, 0.0, False)
    return (nll, s_tot, True)


def _eval_nll_eta_grid(
    eta_grid: np.ndarray,
    z2: np.ndarray,
    mu: np.ndarray,
    d_dbl: float,
    logdet_XtX: float,
) -> np.ndarray:
    """Vectorized evaluation of profiled REML NLL over a 1D eta grid."""
    pos = eta_grid >= 0.0
    a = np.empty_like(eta_grid)
    b = np.empty_like(eta_grid)
    if np.any(pos):
        e_neg = np.exp(-eta_grid[pos])
        inv_d = 1.0 / (1.0 + e_neg)
        a[pos] = e_neg * inv_d
        b[pos] = inv_d
    if np.any(~pos):
        e_pos = np.exp(eta_grid[~pos])
        inv_d = 1.0 / (1.0 + e_pos)
        a[~pos] = inv_d
        b[~pos] = e_pos * inv_d

    v = a[:, None] + b[:, None] * mu[None, :]
    bad = np.any(v <= 0.0, axis=1)
    v_safe = np.where(v > 0.0, v, 1.0)
    logdet_K = np.sum(np.log(v_safe), axis=1)
    quad = np.sum(z2[None, :] / v_safe, axis=1)
    bad |= (~(quad > 0.0)) | (~np.isfinite(quad)) | (~np.isfinite(logdet_K))
    s_tot = np.where(bad, 1.0, quad / d_dbl)
    nll = 0.5 * (logdet_K + d_dbl * (1.0 + np.log(s_tot)) + logdet_XtX)
    nll = np.where(bad | (~np.isfinite(nll)), np.inf, nll)
    return nll


def _brent_minimize(
    func,
    ax: float,
    bx: float,
    tol: float = 1e-11,
    max_iter: int = 100,
) -> tuple[float, float]:
    """Exact Brent's 1D bounded minimization matching C++ brent_minimize."""
    cgold = 0.3819660112501051
    zeps = 1e-13
    a = min(ax, bx)
    b = max(ax, bx)
    x = a + cgold * (b - a)
    w = v = x
    fx = fw = fv = float(func(x))
    d = 0.0
    e = 0.0

    for _ in range(max_iter):
        xm = 0.5 * (a + b)
        tol1 = tol * abs(x) + zeps
        tol2 = 2.0 * tol1
        if abs(x - xm) <= (tol2 - 0.5 * (b - a)):
            break
        use_golden = True
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = 2.0 * (q - r)
            if q > 0.0:
                p = -p
            q = abs(q)
            etemp = e
            e = d
            if abs(p) < abs(0.5 * q * etemp) and p > q * (a - x) and p < q * (b - x):
                d = p / q
                u = x + d
                if (u - a) < tol2 or (b - u) < tol2:
                    d = tol1 if xm >= x else -tol1
                use_golden = False
        if use_golden:
            e = (a - x) if x >= xm else (b - x)
            d = cgold * e
        u = (x + d) if abs(d) >= tol1 else (x + (tol1 if d > 0.0 else -tol1))
        fu = float(func(u))
        if fu <= fx:
            if u >= x:
                a = x
            else:
                b = x
            v, fv = w, fw
            w, fw = x, fx
            x, fx = u, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return (x, fx)


_BASE_ETA_GRID = np.arange(-40.0, 41.0, 1.0, dtype=np.float64)


def fit_reml_from_z2(
    z2: np.ndarray,
    mu: np.ndarray,
    scale_A: float,
    true_mean_lam: float,
    logdet_XtX: float,
    y_norm2: float = 0.0,
) -> dict[str, Any]:
    """Closed-interval h2 in [0, 1] profiled REML solver in error-contrast eigenbasis."""
    d = z2.size
    d_dbl = float(d)
    fail = {
        "sg2": np.nan,
        "se2": np.nan,
        "logL": -np.inf,
        "logL_null": -np.inf,
        "lrt": np.nan,
        "h2": np.nan,
        "ok": False,
        "at_upper": False,
        "singular_unbounded": False,
        "unidentifiable": False,
    }

    if d <= 0 or not np.all(np.isfinite(z2)):
        return fail
    z2_sum = float(np.sum(z2))
    if not (z2_sum > 0.0) or not np.isfinite(z2_sum) or (y_norm2 > 0.0 and z2_sum <= 1e-24 * y_norm2):
        return fail

    nll0, s_tot0, ok0 = _eval_nll_h2(0.0, z2, mu, d_dbl, logdet_XtX)
    if not ok0:
        return fail
    logL_null = -nll0

    max_mu = float(np.max(mu))
    if not (true_mean_lam > 0.0) or not (max_mu > 0.0):
        return {
            "sg2": 0.0,
            "se2": s_tot0,
            "logL": logL_null,
            "logL_null": logL_null,
            "lrt": 0.0,
            "h2": 0.0,
            "ok": True,
            "at_upper": False,
            "singular_unbounded": False,
            "unidentifiable": False,
        }

    min_mu = float(np.min(mu))
    if d == 1 or (max_mu - min_mu) <= 1e-10 * max_mu:
        return {
            "sg2": np.nan,
            "se2": np.nan,
            "logL": logL_null,
            "logL_null": logL_null,
            "lrt": 0.0,
            "h2": np.nan,
            "ok": False,
            "at_upper": False,
            "singular_unbounded": False,
            "unidentifiable": True,
        }

    is_singular_K = min_mu <= 1e-14 * max_mu
    if is_singular_K:
        null_energy = float(np.sum(z2[mu <= 1e-14 * max_mu]))
        if null_energy <= 1e-24 * max(z2_sum, y_norm2):
            return {
                "sg2": np.nan,
                "se2": np.nan,
                "logL": np.inf,
                "logL_null": logL_null,
                "lrt": np.nan,
                "h2": 1.0,
                "ok": False,
                "at_upper": True,
                "singular_unbounded": True,
                "unidentifiable": False,
            }

    grid_eta = list(_BASE_ETA_GRID)
    grid_nll = list(_eval_nll_eta_grid(_BASE_ETA_GRID, z2, mu, d_dbl, logdet_XtX))

    cur_eta = grid_eta[-1]
    cur_nll = grid_nll[-1]
    prev_nll = grid_nll[-2]
    step = 5.0
    while np.isfinite(cur_nll) and cur_nll < prev_nll - 1e-12 and cur_eta < 650.0:
        next_eta = cur_eta + step
        next_nll, _, _ = _eval_nll_eta(next_eta, z2, mu, d_dbl, logdet_XtX)
        grid_eta.append(next_eta)
        grid_nll.append(next_nll)
        prev_nll = cur_nll
        cur_nll = next_nll
        cur_eta = next_eta
        step = min(step * 1.5, 40.0)

    n_grid = len(grid_eta)
    local_mins: list[int] = []
    for i in range(n_grid):
        le_left = (i == 0) or (grid_nll[i] <= grid_nll[i - 1])
        le_right = (i == n_grid - 1) or (grid_nll[i] <= grid_nll[i + 1])
        if le_left and le_right and np.isfinite(grid_nll[i]):
            local_mins.append(i)
    if not local_mins:
        best_i = int(np.argmin(grid_nll))
        if np.isfinite(grid_nll[best_i]):
            local_mins.append(best_i)

    def obj(eta: float) -> float:
        return _eval_nll_eta(eta, z2, mu, d_dbl, logdet_XtX)[0]

    best_nll = nll0
    best_sg2 = 0.0
    best_se2 = s_tot0
    best_h2 = 0.0
    at_upper = False

    for idx in local_mins:
        lo = grid_eta[max(0, idx - 1)]
        hi = grid_eta[min(n_grid - 1, idx + 1)]
        opt_eta, _ = _brent_minimize(obj, lo, hi, tol=1e-11, max_iter=100)
        ev_nll, ev_stot, ev_ok = _eval_nll_eta(opt_eta, z2, mu, d_dbl, logdet_XtX)
        if ev_ok and ev_nll < best_nll - 1e-12:
            best_nll = ev_nll
            a, b = _eta_to_ab(opt_eta)
            best_se2 = a * ev_stot
            best_sg2 = (b / scale_A) * ev_stot
            best_h2 = b
            at_upper = False

    if not is_singular_K:
        nll1, s_tot1, ok1 = _eval_nll_h2(1.0, z2, mu, d_dbl, logdet_XtX)
        if ok1 and nll1 <= best_nll + 1e-12 and nll1 < nll0 - 1e-12:
            best_nll = nll1
            best_se2 = 0.0
            best_sg2 = s_tot1 / scale_A
            best_h2 = 1.0
            at_upper = True

    logL_best = -best_nll
    lrt = max(0.0, 2.0 * (logL_best - logL_null))
    return {
        "sg2": best_sg2,
        "se2": best_se2,
        "logL": logL_best,
        "logL_null": logL_null,
        "lrt": lrt,
        "h2": best_h2,
        "ok": True,
        "at_upper": at_upper,
        "singular_unbounded": False,
        "unidentifiable": False,
    }


def spectral_reml_batch(
    Y_t: np.ndarray,
    X_t: np.ndarray,
    lam: np.ndarray,
) -> dict[str, Any]:
    """Batch exact error-contrast spectral 1D profiled REML across N bulk samples."""
    Y_t = np.asarray(Y_t, dtype=np.float64)
    X_t = np.asarray(X_t, dtype=np.float64)
    lam = np.asarray(lam, dtype=np.float64).ravel()
    n, N = Y_t.shape
    if X_t.shape[0] != n or lam.size != n:
        raise ValueError("Dimension mismatch in spectral_reml_batch: Y_t, X_t, and lam must share row count G.")

    ec = build_error_contrast_space(X_t, lam)
    if not ec.valid:
        raise ValueError("Failed to build valid error-contrast space (check G > rank(X) and finite inputs).")

    Z_ec = ec.QW.T @ Y_t
    y_norm2s = np.sum(Y_t * Y_t, axis=0)

    sg2 = np.full(N, np.nan, dtype=np.float64)
    se2 = np.full(N, np.nan, dtype=np.float64)
    logL = np.full(N, -np.inf, dtype=np.float64)
    logL_null = np.full(N, -np.inf, dtype=np.float64)
    lrt = np.full(N, np.nan, dtype=np.float64)
    h2 = np.full(N, np.nan, dtype=np.float64)
    tau = np.full(N, np.nan, dtype=np.float64)
    ok = np.zeros(N, dtype=bool)
    at_upper = np.zeros(N, dtype=bool)
    singular_unbounded = np.zeros(N, dtype=bool)
    unidentifiable = np.zeros(N, dtype=bool)

    for j in range(N):
        z2 = Z_ec[:, j] ** 2
        fit = fit_reml_from_z2(z2, ec.mu, ec.scale_A, ec.true_mean_lam, ec.logdet_XtX, float(y_norm2s[j]))
        sg2[j] = fit["sg2"]
        se2[j] = fit["se2"]
        logL[j] = fit["logL"]
        logL_null[j] = fit["logL_null"]
        lrt[j] = fit["lrt"]
        h2[j] = fit["h2"]
        if fit["ok"]:
            if fit["se2"] > 0.0:
                tau[j] = fit["sg2"] / fit["se2"]
            elif fit["sg2"] > 0.0:
                tau[j] = np.inf
            else:
                tau[j] = 0.0
        ok[j] = fit["ok"]
        at_upper[j] = fit["at_upper"]
        singular_unbounded[j] = fit["singular_unbounded"]
        unidentifiable[j] = fit["unidentifiable"]

    return {
        "sg2": sg2,
        "se2": se2,
        "logL": logL,
        "logL_null": logL_null,
        "lrt": lrt,
        "h2": h2,
        "tau": tau,
        "ok": ok,
        "at_upper": at_upper,
        "singular_unbounded": singular_unbounded,
        "unidentifiable": unidentifiable,
        "rank_X": ec.rank_X,
        "df": ec.d,
    }


def spectral_gls_batch(
    Y_t: np.ndarray,
    X_t: np.ndarray,
    E_t: np.ndarray,
    sg2: np.ndarray,
    se2: np.ndarray,
    lam: np.ndarray,
) -> dict[str, np.ndarray]:
    """Vectorized Frisch-Waugh-Lovell GLS in the error-contrast eigenbasis."""
    Y_t = np.asarray(Y_t, dtype=np.float64)
    X_t = np.asarray(X_t, dtype=np.float64)
    E_t = np.asarray(E_t, dtype=np.float64)
    sg2 = np.asarray(sg2, dtype=np.float64).ravel()
    se2 = np.asarray(se2, dtype=np.float64).ravel()
    lam = np.asarray(lam, dtype=np.float64).ravel()

    n, N = Y_t.shape
    M = E_t.shape[1]
    if X_t.shape[0] != n or E_t.shape[0] != n or lam.size != n or sg2.size != N or se2.size != N:
        raise ValueError("Dimension mismatch in spectral_gls_batch.")

    ec = build_error_contrast_space(X_t, lam)
    if not ec.valid:
        raise ValueError("Invalid error-contrast space in spectral_gls_batch.")

    Z_ec = ec.QW.T @ Y_t
    E_ec = ec.QW.T @ E_t
    E_full_norm2 = np.sum(E_t * E_t, axis=0)
    E_ec_norm2 = np.sum(E_ec * E_ec, axis=0)
    mu_phys = ec.mu * ec.scale_A

    beta = np.full((M, N), np.nan, dtype=np.float64)
    se = np.full((M, N), np.nan, dtype=np.float64)
    ident = np.zeros((M, N), dtype=bool)

    for j in range(N):
        if (
            not np.isfinite(sg2[j])
            or not np.isfinite(se2[j])
            or sg2[j] < 0.0
            or se2[j] < 0.0
            or (sg2[j] == 0.0 and se2[j] == 0.0)
        ):
            continue
        v = sg2[j] * mu_phys + se2[j]
        v_max = float(np.max(v))
        if not (v_max > 0.0) or not np.all(np.isfinite(v)) or np.any(v <= 0.0):
            continue
        inv_vs = v_max / v
        ivz = Z_ec[:, j] * inv_vs
        num = E_ec.T @ ivz
        ivE = E_ec * inv_vs[:, None]
        den = np.sum(E_ec * ivE, axis=0)

        ok_m = (
            (E_full_norm2 > 0.0)
            & (E_ec_norm2 > 1e-12 * E_full_norm2)
            & (den > 0.0)
            & np.isfinite(den)
            & np.isfinite(num)
        )
        ident[:, j] = ok_m
        beta[ok_m, j] = num[ok_m] / den[ok_m]
        se[ok_m, j] = np.sqrt(v_max / den[ok_m])

    return {"beta": beta, "se": se, "identifiable": ident}


def spectral_gp_blup_batch(
    Y_t: np.ndarray,
    X_t: np.ndarray,
    E_t: np.ndarray,
    K: np.ndarray,
    sg2: np.ndarray,
    se2: np.ndarray,
    lam: np.ndarray,
    c_w: np.ndarray,
) -> dict[str, np.ndarray]:
    """Exact Bayesian GP posterior mean, conditional SD, and score direction."""
    Y_t = np.asarray(Y_t, dtype=np.float64)
    X_t = np.asarray(X_t, dtype=np.float64)
    E_t = np.asarray(E_t, dtype=np.float64)
    K = np.asarray(K, dtype=np.float64)
    sg2 = np.asarray(sg2, dtype=np.float64).ravel()
    se2 = np.asarray(se2, dtype=np.float64).ravel()
    lam = np.asarray(lam, dtype=np.float64).ravel()
    c_w = np.asarray(c_w, dtype=np.float64).ravel()

    n, N = Y_t.shape
    M = E_t.shape[1]
    if (
        X_t.shape[0] != n
        or E_t.shape[0] != n
        or lam.size != n
        or K.shape != (M, M)
        or sg2.size != N
        or se2.size != N
        or c_w.size != N
    ):
        raise ValueError("Dimension mismatch in spectral_gp_blup_batch.")

    ec = build_error_contrast_space(X_t, lam)
    if not ec.valid:
        raise ValueError("Invalid error-contrast space in spectral_gp_blup_batch.")

    Z_ec = ec.QW.T @ Y_t
    E_ec = ec.QW.T @ E_t
    mu_phys = ec.mu * ec.scale_A

    w_blup = np.full((M, N), np.nan, dtype=np.float64)
    w_deshrunk = np.full((M, N), np.nan, dtype=np.float64)
    post_se = np.full((M, N), np.nan, dtype=np.float64)
    score_dir = np.full((M, N), np.nan, dtype=np.float64)
    zero_signal = np.zeros(N, dtype=bool)
    deshrink_ok = np.zeros((M, N), dtype=bool)

    if M == 0:
        return {
            "w_blup": w_blup,
            "w_deshrunk": w_deshrunk,
            "post_se": post_se,
            "score_dir": score_dir,
            "zero_signal": zero_signal,
            "deshrink_ok": deshrink_ok,
        }

    for j in range(N):
        if (
            not np.isfinite(sg2[j])
            or not np.isfinite(se2[j])
            or not np.isfinite(c_w[j])
            or sg2[j] < 0.0
            or se2[j] < 0.0
            or c_w[j] < 0.0
            or (sg2[j] == 0.0 and se2[j] == 0.0)
        ):
            continue

        v = sg2[j] * mu_phys + se2[j]
        v_valid = bool(np.all(np.isfinite(v)) and np.all(v > 0.0))

        if c_w[j] <= 0.0:
            w_blup[:, j] = 0.0
            w_deshrunk[:, j] = 0.0
            post_se[:, j] = 0.0
            zero_signal[j] = True
            if v_valid:
                ivz = Z_ec[:, j] / v
                score_dir[:, j] = K @ (E_ec.T @ ivz)
            continue

        if not v_valid:
            continue

        inv_v = 1.0 / v
        ivz = Z_ec[:, j] * inv_v
        EtPy = E_ec.T @ ivz
        KEtPy = K @ EtPy
        score_dir[:, j] = KEtPy

        wb = c_w[j] * KEtPy
        w_blup[:, j] = wb

        ivE = E_ec * inv_v[:, None]
        EtPE = E_ec.T @ ivE
        KEtPE = K @ EtPE

        gain = c_w[j] * np.sum(KEtPE, axis=1)
        g_max = float(np.max(gain))
        g_thresh = max(1e-3 * max(g_max, 0.0), 1e-12)
        ok_g = np.isfinite(gain) & (gain > g_thresh)
        w_deshrunk[ok_g, j] = wb[ok_g] / gain[ok_g]
        deshrink_ok[:, j] = ok_g

        C_mat = c_w[j] * K
        W_EC = (E_ec @ C_mat) * np.sqrt(inv_v)[:, None]
        post_var = np.diag(C_mat) - np.sum(W_EC * W_EC, axis=0)
        post_se[:, j] = np.sqrt(np.maximum(post_var, 0.0))

    return {
        "w_blup": w_blup,
        "w_deshrunk": w_deshrunk,
        "post_se": post_se,
        "score_dir": score_dir,
        "zero_signal": zero_signal,
        "deshrink_ok": deshrink_ok,
    }


def spectral_var_explain(
    Y_t: np.ndarray,
    X_t: np.ndarray,
    lam: np.ndarray,
    n_rlrt_sim: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Standardized reference PVE, exact Crainiceanu-Ruppert RLRT, and 2x2 Fisher Wald."""
    Y_t = np.asarray(Y_t, dtype=np.float64)
    X_t = np.asarray(X_t, dtype=np.float64)
    lam = np.asarray(lam, dtype=np.float64).ravel()
    n, N = Y_t.shape
    if X_t.shape[0] != n or lam.size != n:
        raise ValueError("Dimension mismatch in spectral_var_explain.")

    ec = build_error_contrast_space(X_t, lam)
    if not ec.valid:
        raise ValueError("Invalid error-contrast space in spectral_var_explain.")

    d = ec.d
    Z_ec = ec.QW.T @ Y_t
    y_norm2s = np.sum(Y_t * Y_t, axis=0)
    mu_arr = ec.mu
    max_mu = float(np.max(mu_arr))
    min_mu = float(np.min(mu_arr))
    is_flat_cov = (max_mu - min_mu) <= 1e-10 * max_mu

    null_rlrt = np.empty(0, dtype=np.float64)
    if (not is_flat_cov) and n_rlrt_sim > 0 and ec.true_mean_lam > 0.0 and max_mu > 0.0:
        rng = np.random.default_rng(int(seed))
        z2_sims = rng.standard_normal((n_rlrt_sim, d)) ** 2
        sim_vals = []
        for b in range(n_rlrt_sim):
            fsim = fit_reml_from_z2(z2_sims[b], mu_arr, ec.scale_A, ec.true_mean_lam, ec.logdet_XtX)
            if fsim["ok"] and np.isfinite(fsim["lrt"]):
                sim_vals.append(fsim["lrt"])
        null_rlrt = np.sort(np.asarray(sim_vals, dtype=np.float64))

    var_exp = np.full(N, np.nan, dtype=np.float64)
    lrt_stat = np.full(N, np.nan, dtype=np.float64)
    wald_stat = np.full(N, np.nan, dtype=np.float64)
    sg2_vec = np.full(N, np.nan, dtype=np.float64)
    se2_vec = np.full(N, np.nan, dtype=np.float64)
    pval_rlrt = np.full(N, np.nan, dtype=np.float64)
    ok_vec = np.zeros(N, dtype=bool)
    wald_ident = np.zeros(N, dtype=bool)

    for j in range(N):
        z2 = Z_ec[:, j] ** 2
        if is_flat_cov:
            z2_sum = float(np.sum(z2))
            has_var = bool(np.all(np.isfinite(z2)) and z2_sum > 0.0 and np.isfinite(z2_sum))
            ok_vec[j] = has_var
            if has_var:
                se2_vec[j] = z2_sum / float(d)
                lrt_stat[j] = 0.0
                pval_rlrt[j] = 1.0
            continue

        fit = fit_reml_from_z2(z2, mu_arr, ec.scale_A, ec.true_mean_lam, ec.logdet_XtX, float(y_norm2s[j]))
        ok_vec[j] = fit["ok"]
        if not fit["ok"]:
            continue

        sg2_vec[j] = fit["sg2"]
        se2_vec[j] = fit["se2"]
        lrt_stat[j] = fit["lrt"]

        g_part = fit["sg2"] * ec.true_mean_lam
        tot = g_part + fit["se2"]
        var_exp[j] = (g_part / tot) if tot > 0.0 else 0.0

        if null_rlrt.size > 0:
            if fit["lrt"] <= 0.0:
                pval_rlrt[j] = 1.0
            else:
                idx_ge = int(np.searchsorted(null_rlrt, fit["lrt"], side="left"))
                n_ge = null_rlrt.size - idx_ge
                pval_rlrt[j] = (1.0 + n_ge) / (1.0 + null_rlrt.size)
        else:
            pval_rlrt[j] = (0.5 * float(stats.chi2.sf(fit["lrt"], df=1.0))) if fit["lrt"] > 0.0 else 1.0

        if not (fit["sg2"] > 0.0):
            wald_stat[j] = 0.0
            wald_ident[j] = True
        else:
            v_phys = fit["sg2"] * (mu_arr * ec.scale_A) + fit["se2"]
            vp_max = float(np.max(v_phys))
            if (vp_max > 0.0) and np.all(np.isfinite(v_phys)) and np.all(v_phys > 0.0):
                inv_vp = vp_max / v_phys
                a = (fit["sg2"] * ec.scale_A / vp_max) * mu_arr * inv_vp
                b = inv_vp
                I11 = 0.5 * float(np.sum(a * a))
                I12 = 0.5 * float(np.sum(a * b))
                I22 = 0.5 * float(np.sum(b * b))
                denom_cs = I11 * I22
                one_minus_rho2 = (1.0 - (I12 * I12) / denom_cs) if denom_cs > 0.0 else 0.0
                if one_minus_rho2 > 1e-10 and I11 > 0.0 and I22 > 0.0:
                    wald_stat[j] = (denom_cs * one_minus_rho2) / I22
                    wald_ident[j] = True

    return {
        "var_exp": var_exp,
        "lrt": lrt_stat,
        "pval_rlrt": pval_rlrt,
        "wald": wald_stat,
        "wald_identifiable": wald_ident,
        "sg2": sg2_vec,
        "se2": se2_vec,
        "ok": ok_vec,
        "n_rlrt_sim": int(null_rlrt.size),
    }
