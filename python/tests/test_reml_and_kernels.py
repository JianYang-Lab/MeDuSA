"""Unit tests for spectral 1D REML, GLS, GP-BLUP, PSD kernels, CAR, distances, and smoothing."""

import numpy as np
import pytest
from scipy import linalg

from medusa.kernels import (
    build_kernel_lowrank,
    build_smoother_matrix,
    compute_A_car_woodbury,
    compute_cell_density_scale,
    compute_gene_weights,
    compute_state_distances,
    make_kernel_matrix,
    normalize_abundance,
    reduce_full_rank_X,
    smooth_abundance,
)
from medusa.reml import (
    build_error_contrast_space,
    spectral_gls_batch,
    spectral_gp_blup_batch,
    spectral_reml_batch,
    spectral_var_explain,
)


def test_spectral_reml_recovers_variance_components():
    rng = np.random.default_rng(123)
    G, c = 120, 40
    Z = rng.normal(size=(G, c))
    A = (Z @ Z.T) / c
    eigvals, U = linalg.eigh(A)
    lam = np.maximum(eigvals, 0.0)
    X = np.column_stack([np.ones(G), rng.normal(size=G)])

    # Generate signal with sg2 = 2.0, se2 = 0.5
    u_true = rng.normal(0.0, np.sqrt(2.0 / c), size=c)
    e_true = rng.normal(0.0, np.sqrt(0.5), size=G)
    y = X @ np.array([1.5, -0.7]) + Z @ u_true + e_true

    fit = spectral_reml_batch(U.T @ y[:, None], U.T @ X, lam)
    assert fit["ok"][0]
    assert fit["sg2"][0] > 0.5
    assert fit["se2"][0] > 0.1
    assert fit["lrt"][0] > 10.0


def test_spectral_reml_boundary_h2_zero():
    rng = np.random.default_rng(7)
    G, c = 80, 20
    Z = rng.normal(size=(G, c))
    A = (Z @ Z.T) / c
    eigvals, U = linalg.eigh(A)
    lam = np.maximum(eigvals, 0.0)
    X = np.ones((G, 1))
    # Pure noise orthogonal to Z
    Q_z, _ = linalg.qr(Z, mode="economic")
    y = rng.normal(size=G)
    y = y - Q_z @ (Q_z.T @ y)

    fit = spectral_reml_batch(U.T @ y[:, None], U.T @ X, lam)
    assert fit["ok"][0]
    assert fit["sg2"][0] == pytest.approx(0.0, abs=1e-10)
    assert fit["lrt"][0] == pytest.approx(0.0, abs=1e-10)


def test_gp_blup_zero_signal_coherence():
    rng = np.random.default_rng(9)
    G, M = 60, 15
    E = rng.normal(size=(G, M))
    X = np.ones((G, 1))
    K, _, _ = make_kernel_matrix(np.abs(np.subtract.outer(np.linspace(0, 1, M), np.linspace(0, 1, M))), ell=0.2)
    A = (E @ K @ E.T) / M
    eigvals, U = linalg.eigh(A)
    lam = np.maximum(eigvals, 0.0)
    y = rng.normal(size=(G, 1))

    out = spectral_gp_blup_batch(
        U.T @ y, U.T @ X, U.T @ E, K,
        sg2=np.array([0.0]), se2=np.array([1.0]), lam=lam, c_w=np.array([0.0]),
    )
    assert out["zero_signal"][0]
    assert np.all(out["w_blup"][:, 0] == 0.0)
    assert np.all(out["post_se"][:, 0] == 0.0)
    assert np.all(np.isfinite(out["score_dir"][:, 0]))


def test_kernels_and_psd_projection():
    M = 20
    t = np.linspace(0.0, 1.0, M)
    D = np.abs(t[:, None] - t[None, :])
    for kname in ("exp", "matern32", "rbf", "diffusion"):
        K, _, _ = make_kernel_matrix(D, ell=0.2, kernel=kname)
        assert K.shape == (M, M)
        assert np.allclose(K, K.T, atol=1e-12)
        assert np.min(linalg.eigvalsh(K)) >= -1e-10


def test_woodbury_car_matches_exact_dense():
    rng = np.random.default_rng(11)
    G, c = 30, 80
    t = np.linspace(0.0, 1.0, c)
    Z = rng.normal(size=(G, c))
    for zero_diag in (False, True):
        lr = build_kernel_lowrank(t, ell=0.3, zero_diag=zero_diag)
        A_wb = compute_A_car_woodbury(Z, lr, phi=0.6)
        W = np.exp(-0.5 * ((t[:, None] - t[None, :]) / 0.3) ** 2)
        if zero_diag:
            np.fill_diagonal(W, 0.0)
        Prec = np.diag(np.sum(W, axis=1)) - 0.6 * W
        A_ex = (Z @ linalg.inv(Prec) @ Z.T) / c
        assert np.allclose(A_wb, A_ex, rtol=1e-5, atol=1e-6)


def test_geodesic_disconnected_mst_bridging():
    coords = np.vstack([
        np.column_stack([np.linspace(0, 0.1, 8), np.zeros(8)]),
        np.column_stack([np.linspace(5.0, 5.1, 8), np.zeros(8)]),
    ])
    with pytest.warns(RuntimeWarning, match="disconnected components"):
        D = compute_state_distances(coords, metric="geodesic", k_nn=3)
    assert np.all(np.isfinite(D))
    assert np.allclose(D, D.T)
    assert np.all(np.diag(D) == 0.0)


def test_smoothing_and_normalization_policies():
    t = np.linspace(0.0, 1.0, 20)
    y = np.sin(np.pi * t)[:, None]
    for sm in ("loess", "kernel", "neighbor"):
        S = build_smoother_matrix(20, smooth_method=sm, time_bin=t)
        assert S.shape == (20, 20)
        ys = smooth_abundance(y, smoother_mat=S)
        assert np.all(np.isfinite(ys))

    z = np.zeros((10, 1))
    assert np.all(np.isnan(normalize_abundance(z, zero_policy="na")))
    assert np.allclose(normalize_abundance(z, zero_policy="uniform"), 0.1)
    assert np.allclose(normalize_abundance(z, zero_policy="zero"), 0.0)

    x = np.array([[-0.5, 0.2, 0.8]]).T
    xn = normalize_abundance(x, method="truncate")
    assert xn[0, 0] == 0.0
    assert np.sum(xn) == pytest.approx(1.0)
