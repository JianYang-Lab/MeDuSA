// MeDuSA v2.0: Exact Error-Contrast Spectral 1D Profiled REML,
// Vectorized FWL-GLS, Two-Component GP-BLUP, Exact Finite-Sample RLRT, and
// Scale-Invariant 2x2 Fisher Information Wald Engine.
//
// Mathematical guarantees:
//   - Rank-revealing pivoted QR of fixed effects X -> exact error-contrast basis Q_perp
//     and spectral decomposition Q_perp^T A_s Q_perp = W diag(mu) W^T.
//   - Closed-interval variance-fraction optimization h^2 in [0, 1] via multi-bracket
//     logit search (eta in [-40, 40], covering tau in [4e-18, 2e17]) + explicit
//     boundary evaluation at h^2 = 0 (sg2 = 0) and h^2 = 1 (se2 = 0 when K_perp > 0).
//   - Zero-signal boundary coherence: c_w == 0 returns exact w = 0, se = 0 (with
//     limiting score direction exposed separately as score_dir).
//   - Safe de-shrinking: non-positive or weak gains yield NA_REAL instead of 1e18 blowup.
//   - Exact finite-sample Crainiceanu-Ruppert (2004) spectral RLRT simulation.
//   - Thread-safe, zero global mutable state, full input validation at native boundary.

#include <Rcpp.h>
#include <RcppEigen.h>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>
#include <random>

// [[Rcpp::depends(RcppEigen)]]

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::ArrayXd;
using Eigen::SelfAdjointEigenSolver;
using Eigen::ColPivHouseholderQR;

namespace medusa_internal {

struct ErrorContrastSpace {
  MatrixXd Q_perp;       // n x d orthonormal basis of col(X)^perp
  MatrixXd W;            // d x d eigenvectors of Q_perp^T diag(lam_s) Q_perp
  VectorXd mu;           // d eigenvalues (non-negative) of Q_perp^T diag(lam_s) Q_perp
  MatrixXd QW;           // n x d combined orthonormal error-contrast eigenbasis (Q_perp * W)
  int n;
  int rank_X;
  int d;
  double scale_A;        // numerical scaling factor (> 0)
  double true_mean_lam;  // physical mean(lam_pos) (>= 0)
  double logdet_XtX;     // log|X_red^T X_red| for rank-reduced X columns
  bool valid;
};

// Build exact orthonormal error-contrast eigenbasis ONCE per candidate covariance A
inline ErrorContrastSpace build_error_contrast_space(
    const MatrixXd &X_t,
    const VectorXd &lam_in) {
  ErrorContrastSpace ec;
  ec.n = X_t.rows();
  ec.valid = false;
  ec.rank_X = 0;
  ec.d = 0;
  ec.scale_A = 1.0;
  ec.true_mean_lam = 0.0;
  ec.logdet_XtX = 0.0;

  if (ec.n < 2 || lam_in.size() != ec.n) {
    return ec;
  }
  // Reject materially negative eigenvalues (beyond tiny numerical roundoff)
  double max_lam = lam_in.maxCoeff();
  double min_lam = lam_in.minCoeff();
  if (!std::isfinite(max_lam) || !std::isfinite(min_lam)) {
    return ec;
  }
  if (!X_t.allFinite()) {
    return ec;
  }
  double neg_tol = (max_lam > 0.0) ? (-1e-6 * max_lam) : 0.0;
  if (min_lam < neg_tol) {
    Rcpp::stop("Random-effect covariance eigenvalues contain materially negative entries.");
  }

  VectorXd lam_pos = lam_in.cwiseMax(0.0);
  ec.true_mean_lam = lam_pos.mean();
  ec.scale_A = (ec.true_mean_lam > 0.0 && std::isfinite(ec.true_mean_lam)) ? ec.true_mean_lam : 1.0;
  VectorXd lam_s = VectorXd::Zero(ec.n);
  if (ec.true_mean_lam > 0.0 && std::isfinite(ec.true_mean_lam)) {
    lam_s = lam_pos / ec.scale_A;
  }

  if (X_t.cols() == 0) {
    ec.rank_X = 0;
    ec.d = ec.n;
    ec.Q_perp = MatrixXd::Identity(ec.n, ec.n);
    ec.logdet_XtX = 0.0;
  } else {
    // Equilibrate nonzero columns of X_t before pivoted QR so scaling units never alters rank
    const int p = X_t.cols();
    VectorXd col_norms(p);
    MatrixXd X_eq(ec.n, p);
    for (int k = 0; k < p; ++k) {
      double cn = X_t.col(k).norm();
      col_norms[k] = cn;
      if (cn > 0.0 && std::isfinite(cn)) {
        X_eq.col(k) = X_t.col(k) / cn;
      } else {
        X_eq.col(k).setZero();
      }
    }
    ColPivHouseholderQR<MatrixXd> qr(X_eq);
    qr.setThreshold(1e-10);
    int r = static_cast<int>(qr.rank());
    ec.rank_X = r;
    ec.d = ec.n - r;
    if (ec.d <= 0) {
      return ec;
    }
    MatrixXd Q_full = qr.householderQ() * MatrixXd::Identity(ec.n, ec.n);
    ec.Q_perp = Q_full.rightCols(ec.d);
    if (r > 0) {
      ArrayXd diag_R = qr.matrixR().topLeftCorner(r, r).diagonal().array().abs();
      double log_scale_sum = 0.0;
      const auto &perm = qr.colsPermutation().indices();
      for (int k = 0; k < r; ++k) {
        double cn = col_norms[perm[k]];
        if (cn > 0.0) log_scale_sum += std::log(cn);
      }
      ec.logdet_XtX = 2.0 * (diag_R.log().sum() + log_scale_sum);
    }
  }

  // K_perp = Q_perp^T diag(lam_s) Q_perp (d x d symmetric PSD); .eval() avoids Eigen aliasing UB
  MatrixXd scaled_Q = ec.Q_perp.array().colwise() * lam_s.array();
  MatrixXd K_perp = ec.Q_perp.transpose() * scaled_Q;
  K_perp = (0.5 * (K_perp + K_perp.transpose())).eval();
  SelfAdjointEigenSolver<MatrixXd> es(K_perp);
  if (es.info() != Eigen::Success) {
    return ec;
  }
  ec.mu = es.eigenvalues().cwiseMax(0.0);
  ec.W = es.eigenvectors();
  ec.QW = ec.Q_perp * ec.W;
  ec.valid = true;
  return ec;
}

struct NllEval {
  double nll;
  double s_tot;
  bool ok;
};

// Exact profiled negative REML log-likelihood at h2 in [0, 1]:
// H(h2) = (1 - h2) * I + h2 * A_s, so eigenvalues on error-contrast space are (1 - h2) + h2 * mu
inline NllEval eval_nll_h2(
    double h2,
    const ArrayXd &z2,
    const ArrayXd &mu,
    double d_dbl,
    double logdet_XtX) {
  ArrayXd v = (1.0 - h2) + h2 * mu;
  if ((v <= 0.0).any()) {
    return {std::numeric_limits<double>::infinity(), 0.0, false};
  }
  double logdet_K = v.log().sum();
  double quad = (z2 / v).sum();
  if (!(quad > 0.0) || !std::isfinite(quad) || !std::isfinite(logdet_K)) {
    return {std::numeric_limits<double>::infinity(), 0.0, false};
  }
  double s_tot = quad / d_dbl;
  double nll = 0.5 * (logdet_K + d_dbl * (1.0 + std::log(s_tot)) + logdet_XtX);
  if (!std::isfinite(nll)) {
    return {std::numeric_limits<double>::infinity(), 0.0, false};
  }
  return {nll, s_tot, true};
}

// Numerically stable logit-parameterized evaluation for eta = log(h2 / (1 - h2)):
// Avoids catastrophic cancellation in (1 - h2) when eta is large (e.g. eta = +35)!
// At tau = exp(eta): H(h2) = (1 / (1 + tau)) * (1 + tau * mu), and
//   1 - h2 = 1 / (1 + exp(eta)) = exp(-eta) / (1 + exp(-eta)) for eta > 0.
inline NllEval eval_nll_eta(
    double eta,
    const ArrayXd &z2,
    const ArrayXd &mu,
    double d_dbl,
    double logdet_XtX) {
  double a, b; // a = 1 - h2, b = h2, computed without underflow/cancellation
  if (eta >= 0.0) {
    double e_neg = std::exp(-eta);
    double inv_denom = 1.0 / (1.0 + e_neg);
    a = e_neg * inv_denom;
    b = inv_denom;
  } else {
    double e_pos = std::exp(eta);
    double inv_denom = 1.0 / (1.0 + e_pos);
    a = inv_denom;
    b = e_pos * inv_denom;
  }
  ArrayXd v = a + b * mu;
  if ((v <= 0.0).any()) {
    return {std::numeric_limits<double>::infinity(), 0.0, false};
  }
  double logdet_K = v.log().sum();
  double quad = (z2 / v).sum();
  if (!(quad > 0.0) || !std::isfinite(quad) || !std::isfinite(logdet_K)) {
    return {std::numeric_limits<double>::infinity(), 0.0, false};
  }
  double s_tot = quad / d_dbl;
  double nll = 0.5 * (logdet_K + d_dbl * (1.0 + std::log(s_tot)) + logdet_XtX);
  if (!std::isfinite(nll)) {
    return {std::numeric_limits<double>::infinity(), 0.0, false};
  }
  return {nll, s_tot, true};
}

// Brent's 1D bounded minimization on [ax, bx]
template <typename Func>
std::pair<double, double> brent_minimize(Func &&f, double ax, double bx, double tol = 1e-11, int max_iter = 100) {
  const double CGOLD = 0.3819660112501051;
  const double ZEPS = 1e-13;
  double a = std::min(ax, bx);
  double b = std::max(ax, bx);
  double x = a + CGOLD * (b - a);
  double w = x, v = x;
  double fx = f(x);
  double fw = fx, fv = fx;
  double d = 0.0, e = 0.0;

  for (int iter = 0; iter < max_iter; ++iter) {
    double xm = 0.5 * (a + b);
    double tol1 = tol * std::fabs(x) + ZEPS;
    double tol2 = 2.0 * tol1;
    if (std::fabs(x - xm) <= (tol2 - 0.5 * (b - a))) {
      break;
    }
    bool use_golden = true;
    if (std::fabs(e) > tol1) {
      double r = (x - w) * (fx - fv);
      double q = (x - v) * (fx - fw);
      double p = (x - v) * q - (x - w) * r;
      q = 2.0 * (q - r);
      if (q > 0.0) p = -p;
      q = std::fabs(q);
      double etemp = e;
      e = d;
      if (std::fabs(p) < std::fabs(0.5 * q * etemp) && p > q * (a - x) && p < q * (b - x)) {
        d = p / q;
        double u = x + d;
        if ((u - a) < tol2 || (b - u) < tol2) {
          d = (xm >= x) ? tol1 : -tol1;
        }
        use_golden = false;
      }
    }
    if (use_golden) {
      e = (x >= xm) ? (a - x) : (b - x);
      d = CGOLD * e;
    }
    double u = (std::fabs(d) >= tol1) ? (x + d) : (x + ((d > 0.0) ? tol1 : -tol1));
    double fu = f(u);
    if (fu <= fx) {
      if (u >= x) a = x; else b = x;
      v = w; fv = fw;
      w = x; fw = fx;
      x = u; fx = fu;
    } else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x) {
        v = w; fv = fw;
        w = u; fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u; fv = fu;
      }
    }
  }
  return {x, fx};
}

struct RemlFit {
  double sg2;
  double se2;
  double logL;
  double logL_null;
  double lrt;
  double h2;        // variance fraction on scaled axis in [0, 1]
  bool ok;
  bool at_upper_boundary;
  bool singular_unbounded;
};

// Exact closed-interval h2 in [0, 1] profiled REML solver in error-contrast eigenbasis
inline RemlFit fit_reml_from_z2(
    const ArrayXd &z2,
    const ArrayXd &mu,
    double scale_A,
    double true_mean_lam,
    double logdet_XtX,
    double y_norm2 = 0.0) {
  const int d = z2.size();
  const double d_dbl = static_cast<double>(d);
  RemlFit fail_fit{NA_REAL, NA_REAL, -std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity(), NA_REAL, NA_REAL, false, false, false};

  if (d <= 0 || !z2.allFinite()) {
    return fail_fit;
  }
  double z2_sum = z2.sum();
  if (!(z2_sum > 0.0) || !std::isfinite(z2_sum) || (y_norm2 > 0.0 && z2_sum <= 1e-24 * y_norm2)) {
    return fail_fit;
  }

  // Exact lower boundary h2 = 0 (sg2 = 0, pure residual)
  NllEval ev0 = eval_nll_h2(0.0, z2, mu, d_dbl, logdet_XtX);
  if (!ev0.ok) {
    return fail_fit;
  }
  double logL_null = -ev0.nll;

  // If A == 0 on error-contrast space, only h2 = 0 is identifiable
  double max_mu = mu.maxCoeff();
  if (!(true_mean_lam > 0.0) || !(max_mu > 0.0)) {
    return {0.0, ev0.s_tot, logL_null, logL_null, 0.0, 0.0, true, false, false};
  }

  // Check singular unboundedness upfront: if K_perp is singular and residual lies strictly in range(K_perp),
  // REML log-likelihood -> +Inf as se2 -> 0+ (no finite MLE exists!)
  double min_mu = mu.minCoeff();
  bool is_singular_K = (min_mu <= 1e-14 * max_mu);
  if (is_singular_K) {
    double null_energy = 0.0;
    for (int i = 0; i < d; ++i) {
      if (mu[i] <= 1e-14 * max_mu) null_energy += z2[i];
    }
    if (null_energy == 0.0) {
      return {NA_REAL, NA_REAL, std::numeric_limits<double>::infinity(),
              logL_null, NA_REAL, 1.0, false, true, true};
    }
  }

  // Multi-scale grid on eta = logit(h2) starting on [-40, 40], expanding right if optimum lies beyond +40
  std::vector<double> grid_eta;
  std::vector<double> grid_nll;
  grid_eta.reserve(100);
  grid_nll.reserve(100);
  for (int i = 0; i <= 80; ++i) {
    double eta_i = -40.0 + 1.0 * i;
    grid_eta.push_back(eta_i);
    grid_nll.push_back(eval_nll_eta(eta_i, z2, mu, d_dbl, logdet_XtX).nll);
  }
  // Dynamically expand upper bracket when profile NLL is still decreasing at eta = 40
  double cur_eta = grid_eta.back();
  double cur_nll = grid_nll.back();
  double prev_nll = grid_nll[grid_nll.size() - 2];
  double step = 5.0;
  while (std::isfinite(cur_nll) && cur_nll < prev_nll - 1e-12 && cur_eta < 650.0) {
    double next_eta = cur_eta + step;
    double next_nll = eval_nll_eta(next_eta, z2, mu, d_dbl, logdet_XtX).nll;
    grid_eta.push_back(next_eta);
    grid_nll.push_back(next_nll);
    prev_nll = cur_nll;
    cur_nll = next_nll;
    cur_eta = next_eta;
    step = std::min(step * 1.5, 40.0);
  }
  const int n_grid = static_cast<int>(grid_eta.size());

  // Identify ALL local-minimum brackets on the grid
  std::vector<int> local_mins;
  for (int i = 0; i < n_grid; ++i) {
    bool le_left  = (i == 0) || (grid_nll[i] <= grid_nll[i - 1]);
    bool le_right = (i == n_grid - 1) || (grid_nll[i] <= grid_nll[i + 1]);
    if (le_left && le_right && std::isfinite(grid_nll[i])) {
      local_mins.push_back(i);
    }
  }
  if (local_mins.empty()) {
    int best_i = 0;
    for (int i = 1; i < n_grid; ++i) {
      if (grid_nll[i] < grid_nll[best_i]) best_i = i;
    }
    if (std::isfinite(grid_nll[best_i])) local_mins.push_back(best_i);
  }

  auto obj = [&](double eta) {
    return eval_nll_eta(eta, z2, mu, d_dbl, logdet_XtX).nll;
  };

  double best_nll = ev0.nll;
  double best_sg2 = 0.0;
  double best_se2 = ev0.s_tot;
  double best_h2  = 0.0;
  bool at_upper = false;

  for (int idx : local_mins) {
    double lo = grid_eta[std::max(0, idx - 1)];
    double hi = grid_eta[std::min(n_grid - 1, idx + 1)];
    auto opt = brent_minimize(obj, lo, hi, 1e-11, 100);
    NllEval ev = eval_nll_eta(opt.first, z2, mu, d_dbl, logdet_XtX);
    if (ev.ok && ev.nll < best_nll - 1e-12) {
      best_nll = ev.nll;
      double eta = opt.first;
      double a, b;
      if (eta >= 0.0) {
        double e_neg = std::exp(-eta);
        a = e_neg / (1.0 + e_neg);
        b = 1.0 / (1.0 + e_neg);
      } else {
        double e_pos = std::exp(eta);
        a = 1.0 / (1.0 + e_pos);
        b = e_pos / (1.0 + e_pos);
      }
      best_se2 = a * ev.s_tot;
      best_sg2 = (b / scale_A) * ev.s_tot;
      best_h2  = b;
      at_upper = false;
    }
  }

  // Exact upper boundary h2 = 1 (se2 = 0, pure random effect) when K_perp is nonsingular
  if (!is_singular_K) {
    NllEval ev1 = eval_nll_h2(1.0, z2, mu, d_dbl, logdet_XtX);
    if (ev1.ok && ev1.nll <= best_nll + 1e-12 && ev1.nll < ev0.nll - 1e-12) {
      best_nll = ev1.nll;
      best_se2 = 0.0;
      best_sg2 = ev1.s_tot / scale_A;
      best_h2  = 1.0;
      at_upper = true;
    }
  }

  double logL_best = -best_nll;
  double lrt = std::max(0.0, 2.0 * (logL_best - logL_null));
  return {best_sg2, best_se2, logL_best, logL_null, lrt, best_h2, true, at_upper, false};
}

} // namespace medusa_internal

// [[Rcpp::export]]
Rcpp::List spectral_reml_batch_cpp(
    const Eigen::MatrixXd &Y_t,
    const Eigen::MatrixXd &X_t,
    const Eigen::VectorXd &lam) {
  const int n = Y_t.rows();
  const int N = Y_t.cols();
  if (X_t.rows() != n || lam.size() != n) {
    Rcpp::stop("Dimension mismatch in spectral_reml_batch_cpp: Y_t, X_t, and lam must share row dimension G.");
  }
  auto ec = medusa_internal::build_error_contrast_space(X_t, lam);
  if (!ec.valid) {
    Rcpp::stop("Failed to build valid error-contrast space (check G > rank(X) and finite inputs).");
  }

  MatrixXd Z_ec = ec.QW.transpose() * Y_t; // d x N
  ArrayXd mu_arr = ec.mu.array();

  Rcpp::NumericVector sg2(N), se2(N), logL(N), logL_null(N), lrt(N), h2(N), tau(N);
  Rcpp::LogicalVector ok(N), at_upper(N), singular_unbounded(N);

  for (int j = 0; j < N; ++j) {
    ArrayXd z2 = Z_ec.col(j).array().square();
    auto fit = medusa_internal::fit_reml_from_z2(z2, mu_arr, ec.scale_A, ec.true_mean_lam, ec.logdet_XtX, Y_t.col(j).squaredNorm());
    sg2[j] = fit.sg2;
    se2[j] = fit.se2;
    logL[j] = fit.logL;
    logL_null[j] = fit.logL_null;
    lrt[j] = fit.lrt;
    h2[j] = fit.h2;
    tau[j] = (fit.ok && fit.se2 > 0.0) ? (fit.sg2 / fit.se2) : (fit.ok && fit.sg2 > 0.0 ? R_PosInf : (fit.ok ? 0.0 : NA_REAL));
    ok[j] = fit.ok;
    at_upper[j] = fit.at_upper_boundary;
    singular_unbounded[j] = fit.singular_unbounded;
  }

  return Rcpp::List::create(
      Rcpp::Named("sg2") = sg2,
      Rcpp::Named("se2") = se2,
      Rcpp::Named("logL") = logL,
      Rcpp::Named("logL_null") = logL_null,
      Rcpp::Named("lrt") = lrt,
      Rcpp::Named("h2") = h2,
      Rcpp::Named("tau") = tau,
      Rcpp::Named("ok") = ok,
      Rcpp::Named("at_upper") = at_upper,
      Rcpp::Named("singular_unbounded") = singular_unbounded,
      Rcpp::Named("rank_X") = ec.rank_X,
      Rcpp::Named("df") = ec.d);
}

// [[Rcpp::export]]
Rcpp::List spectral_gls_batch_cpp(
    const Eigen::MatrixXd &Y_t,
    const Eigen::MatrixXd &X_t,
    const Eigen::MatrixXd &E_t,
    const Eigen::VectorXd &sg2,
    const Eigen::VectorXd &se2,
    const Eigen::VectorXd &lam) {
  const int n = Y_t.rows();
  const int N = Y_t.cols();
  const int M = E_t.cols();
  if (X_t.rows() != n || E_t.rows() != n || lam.size() != n || sg2.size() != N || se2.size() != N) {
    Rcpp::stop("Dimension mismatch in spectral_gls_batch_cpp.");
  }
  auto ec = medusa_internal::build_error_contrast_space(X_t, lam);
  if (!ec.valid) {
    Rcpp::stop("Invalid error-contrast space in spectral_gls_batch_cpp.");
  }

  MatrixXd Z_ec = ec.QW.transpose() * Y_t; // d x N
  MatrixXd E_ec = ec.QW.transpose() * E_t; // d x M
  ArrayXd E_full_norm2 = E_t.array().square().colwise().sum().transpose();
  ArrayXd E_ec_norm2   = E_ec.array().square().colwise().sum().transpose();
  ArrayXd mu_phys = ec.mu.array() * ec.scale_A;

  MatrixXd beta = MatrixXd::Constant(M, N, NA_REAL);
  MatrixXd se   = MatrixXd::Constant(M, N, NA_REAL);
  Rcpp::LogicalMatrix ident(M, N);

  for (int j = 0; j < N; ++j) {
    if (!std::isfinite(sg2[j]) || !std::isfinite(se2[j]) || sg2[j] < 0.0 || se2[j] < 0.0 ||
        (sg2[j] == 0.0 && se2[j] == 0.0)) {
      for (int m = 0; m < M; ++m) ident(m, j) = false;
      continue;
    }
    ArrayXd v = sg2[j] * mu_phys + se2[j];
    double v_max = v.maxCoeff();
    if (!(v_max > 0.0) || !v.allFinite() || (v <= 0.0).any()) {
      for (int m = 0; m < M; ++m) ident(m, j) = false;
      continue;
    }
    // Scale by v_max so extreme-ratio positive diagonal entries never underflow/overflow
    ArrayXd inv_vs = v_max / v;
    VectorXd ivz = Z_ec.col(j).array() * inv_vs;
    VectorXd num = E_ec.transpose() * ivz; // scaled by v_max

    MatrixXd ivE = E_ec.array().colwise() * inv_vs;
    ArrayXd den = (E_ec.array() * ivE.array()).colwise().sum().transpose(); // scaled by v_max

    for (int m = 0; m < M; ++m) {
      bool ok_m = (E_full_norm2[m] > 0.0) &&
                  (E_ec_norm2[m] > 1e-12 * E_full_norm2[m]) &&
                  (den[m] > 0.0) && std::isfinite(den[m]) && std::isfinite(num[m]);
      ident(m, j) = ok_m;
      if (ok_m) {
        beta(m, j) = num[m] / den[m];
        se(m, j)   = std::sqrt(v_max / den[m]);
      }
    }
  }
  return Rcpp::List::create(
      Rcpp::Named("beta") = beta,
      Rcpp::Named("se") = se,
      Rcpp::Named("identifiable") = ident);
}

// [[Rcpp::export]]
Rcpp::List spectral_gp_blup_batch_cpp(
    const Eigen::MatrixXd &Y_t,
    const Eigen::MatrixXd &X_t,
    const Eigen::MatrixXd &E_t,
    const Eigen::MatrixXd &K,
    const Eigen::VectorXd &sg2,
    const Eigen::VectorXd &se2,
    const Eigen::VectorXd &lam,
    const Eigen::VectorXd &c_w) {
  const int n = Y_t.rows();
  const int N = Y_t.cols();
  const int M = E_t.cols();
  if (X_t.rows() != n || E_t.rows() != n || lam.size() != n ||
      K.rows() != M || K.cols() != M ||
      sg2.size() != N || se2.size() != N || c_w.size() != N) {
    Rcpp::stop("Dimension mismatch in spectral_gp_blup_batch_cpp.");
  }
  auto ec = medusa_internal::build_error_contrast_space(X_t, lam);
  if (!ec.valid) {
    Rcpp::stop("Invalid error-contrast space in spectral_gp_blup_batch_cpp.");
  }

  MatrixXd Z_ec = ec.QW.transpose() * Y_t; // d x N
  MatrixXd E_ec = ec.QW.transpose() * E_t; // d x M
  ArrayXd mu_phys = ec.mu.array() * ec.scale_A;

  MatrixXd w_blup     = MatrixXd::Constant(M, N, NA_REAL);
  MatrixXd w_deshrunk = MatrixXd::Constant(M, N, NA_REAL);
  MatrixXd post_se    = MatrixXd::Constant(M, N, NA_REAL);
  MatrixXd score_dir  = MatrixXd::Constant(M, N, NA_REAL);
  Rcpp::LogicalVector zero_signal(N);
  Rcpp::LogicalMatrix deshrink_ok(M, N);

  if (M == 0) {
    return Rcpp::List::create(
        Rcpp::Named("w_blup") = w_blup,
        Rcpp::Named("w_deshrunk") = w_deshrunk,
        Rcpp::Named("post_se") = post_se,
        Rcpp::Named("score_dir") = score_dir,
        Rcpp::Named("zero_signal") = zero_signal,
        Rcpp::Named("deshrink_ok") = deshrink_ok);
  }

  for (int j = 0; j < N; ++j) {
    zero_signal[j] = false;
    for (int m = 0; m < M; ++m) deshrink_ok(m, j) = false;

    if (!std::isfinite(sg2[j]) || !std::isfinite(se2[j]) || !std::isfinite(c_w[j]) ||
        sg2[j] < 0.0 || se2[j] < 0.0 || c_w[j] < 0.0 ||
        (sg2[j] == 0.0 && se2[j] == 0.0)) {
      continue;
    }

    ArrayXd v = sg2[j] * mu_phys + se2[j];
    bool v_valid = v.allFinite() && (v > 0.0).all();

    // Exact zero-signal boundary coherence: handle c_w == 0 independently of score_dir
    if (c_w[j] <= 0.0) {
      w_blup.col(j).setZero();
      w_deshrunk.col(j).setZero();
      post_se.col(j).setZero();
      zero_signal[j] = true;
      if (v_valid) {
        VectorXd ivz = Z_ec.col(j).array() / v;
        score_dir.col(j) = K * (E_ec.transpose() * ivz);
      }
      continue;
    }

    if (!v_valid) {
      continue;
    }
    ArrayXd inv_v = 1.0 / v;
    VectorXd ivz = Z_ec.col(j).array() * inv_v;
    VectorXd EtPy = E_ec.transpose() * ivz; // Exact E_t^T P_V y_t
    VectorXd KEtPy = K * EtPy;
    score_dir.col(j) = KEtPy;

    VectorXd wb = c_w[j] * KEtPy;
    w_blup.col(j) = wb;

    // Exact PSD E_t^T P_V E_t = E_ec^T diag(inv_v) E_ec (zero subtraction cancellation)
    MatrixXd ivE = E_ec.array().colwise() * inv_v;
    MatrixXd EtPE = E_ec.transpose() * ivE;
    MatrixXd KEtPE = K * EtPE;

    // Safe de-shrinking: return NA when gain is non-positive or tiny
    ArrayXd gain = c_w[j] * KEtPE.rowwise().sum().array();
    double g_max = gain.maxCoeff();
    double g_thresh = std::max(1e-3 * std::max(g_max, 0.0), 1e-12);
    for (int m = 0; m < M; ++m) {
      if (std::isfinite(gain[m]) && gain[m] > g_thresh) {
        w_deshrunk(m, j) = wb[m] / gain[m];
        deshrink_ok(m, j) = true;
      } else {
        w_deshrunk(m, j) = NA_REAL;
        deshrink_ok(m, j) = false;
      }
    }

    // Exact Gaussian plug-in posterior variance diagonal via whitened E_ec * C (avoids c_w^2 overflow)
    MatrixXd C_mat = c_w[j] * K;
    MatrixXd W_EC = (E_ec * C_mat).array().colwise() * inv_v.sqrt();
    ArrayXd post_var = C_mat.diagonal().array() - W_EC.array().square().colwise().sum().transpose();
    post_se.col(j) = post_var.cwiseMax(0.0).sqrt();
  }

  return Rcpp::List::create(
      Rcpp::Named("w_blup") = w_blup,
      Rcpp::Named("w_deshrunk") = w_deshrunk,
      Rcpp::Named("post_se") = post_se,
      Rcpp::Named("score_dir") = score_dir,
      Rcpp::Named("zero_signal") = zero_signal,
      Rcpp::Named("deshrink_ok") = deshrink_ok);
}

// [[Rcpp::export]]
Rcpp::List spectral_var_explain_cpp(
    const Eigen::MatrixXd &Y_t,
    const Eigen::MatrixXd &X_t,
    const Eigen::VectorXd &lam,
    int n_rlrt_sim = 2000,
    int seed = 42) {
  const int n = Y_t.rows();
  const int N = Y_t.cols();
  if (X_t.rows() != n || lam.size() != n) {
    Rcpp::stop("Dimension mismatch in spectral_var_explain_cpp.");
  }
  auto ec = medusa_internal::build_error_contrast_space(X_t, lam);
  if (!ec.valid) {
    Rcpp::stop("Invalid error-contrast space in spectral_var_explain_cpp.");
  }

  const int d = ec.d;
  MatrixXd Z_ec = ec.QW.transpose() * Y_t; // d x N
  ArrayXd mu_arr = ec.mu.array();

  Rcpp::NumericVector var_exp(N), lrt_stat(N), wald_stat(N), sg2_vec(N), se2_vec(N), pval_rlrt(N);
  Rcpp::LogicalVector ok_vec(N), wald_ident(N);

  bool is_flat_cov = (mu_arr.maxCoeff() - mu_arr.minCoeff()) <= 1e-10 * mu_arr.maxCoeff();

  // Exact finite-sample Crainiceanu-Ruppert (2004) RLRT null simulation (shared across all N bulks!)
  std::vector<double> null_rlrt;
  if (!is_flat_cov && n_rlrt_sim > 0 && ec.true_mean_lam > 0.0 && mu_arr.maxCoeff() > 0.0) {
    null_rlrt.reserve(n_rlrt_sim);
    std::mt19937_64 rng(static_cast<uint64_t>(seed));
    std::normal_distribution<double> norm01(0.0, 1.0);
    ArrayXd z2_sim(d);
    for (int b = 0; b < n_rlrt_sim; ++b) {
      if ((b & 255) == 0) Rcpp::checkUserInterrupt();
      for (int i = 0; i < d; ++i) {
        double g = norm01(rng);
        z2_sim[i] = g * g;
      }
      auto fsim = medusa_internal::fit_reml_from_z2(z2_sim, mu_arr, ec.scale_A, ec.true_mean_lam, ec.logdet_XtX);
      if (fsim.ok && std::isfinite(fsim.lrt)) {
        null_rlrt.push_back(fsim.lrt);
      }
    }
    std::sort(null_rlrt.begin(), null_rlrt.end());
  }

  for (int j = 0; j < N; ++j) {
    ArrayXd z2 = Z_ec.col(j).array().square();
    if (is_flat_cov) {
      double z2_sum = z2.sum();
      bool has_var = z2.allFinite() && (z2_sum > 0.0) && std::isfinite(z2_sum);
      ok_vec[j] = has_var;
      var_exp[j] = NA_REAL;
      sg2_vec[j] = NA_REAL;
      se2_vec[j] = has_var ? (z2_sum / static_cast<double>(d)) : NA_REAL;
      lrt_stat[j] = has_var ? 0.0 : NA_REAL;
      pval_rlrt[j] = has_var ? 1.0 : NA_REAL;
      wald_stat[j] = NA_REAL;
      wald_ident[j] = false;
      continue;
    }
    auto fit = medusa_internal::fit_reml_from_z2(z2, mu_arr, ec.scale_A, ec.true_mean_lam, ec.logdet_XtX, Y_t.col(j).squaredNorm());
    ok_vec[j] = fit.ok;
    if (!fit.ok) {
      var_exp[j] = lrt_stat[j] = wald_stat[j] = sg2_vec[j] = se2_vec[j] = pval_rlrt[j] = NA_REAL;
      wald_ident[j] = false;
      continue;
    }
    sg2_vec[j] = fit.sg2;
    se2_vec[j] = fit.se2;
    lrt_stat[j] = fit.lrt;

    // Separate true physical trace mean(lam_pos) from numerical scale_A
    double g_part = fit.sg2 * ec.true_mean_lam;
    double tot = g_part + fit.se2;
    var_exp[j] = (tot > 0.0) ? (g_part / tot) : 0.0;

    // Exact finite-sample RLRT p-value from shared null spectrum
    if (!null_rlrt.empty()) {
      if (fit.lrt <= 0.0) {
        pval_rlrt[j] = 1.0;
      } else {
        auto it = std::lower_bound(null_rlrt.begin(), null_rlrt.end(), fit.lrt);
        int n_ge = static_cast<int>(null_rlrt.end() - it);
        pval_rlrt[j] = (1.0 + static_cast<double>(n_ge)) / (1.0 + static_cast<double>(null_rlrt.size()));
      }
    } else {
      pval_rlrt[j] = (fit.lrt > 0.0) ? (0.5 * R::pchisq(fit.lrt, 1.0, 0, 0)) : 1.0;
    }

    // Scale-invariant exact 2x2 REML Fisher Information in error-contrast space:
    // In dimensionless coords v_tilde = (1 - h2) + h2 * mu:
    //   I11 = 0.5 * sum((mu / v_tilde)^2), I12 = 0.5 * sum(mu / v_tilde^2), I22 = 0.5 * sum(1 / v_tilde^2)
    // Wald statistic for sg2 = 0 is scale-invariant: W = (h2^2) / (I22 / detI) * d?
    // Wait: Var(sg2_hat) = (s_tot^2 / scale_A^2) * I22 / detI => sg2_hat^2 / Var(sg2_hat) = h2^2 * detI / I22!
    bool is_flat_cov = (mu_arr.maxCoeff() - mu_arr.minCoeff()) <= 1e-10 * mu_arr.maxCoeff();
    if (is_flat_cov) {
      wald_stat[j] = NA_REAL;
      wald_ident[j] = false;
    } else if (!(fit.sg2 > 0.0)) {
      wald_stat[j] = 0.0;
      wald_ident[j] = true;
    } else {
      // Compute Fisher info directly from fitted (sg2, se2) with scaled weights (avoids 1-h2 cancellation)
      ArrayXd v_phys = fit.sg2 * (mu_arr * ec.scale_A) + fit.se2;
      double vp_max = v_phys.maxCoeff();
      if (!(vp_max > 0.0) || !v_phys.allFinite() || (v_phys <= 0.0).any()) {
        wald_stat[j] = NA_REAL;
        wald_ident[j] = false;
      } else {
        ArrayXd inv_vp = vp_max / v_phys;
        ArrayXd a = (fit.sg2 * ec.scale_A / vp_max) * mu_arr * inv_vp;
        ArrayXd b = inv_vp;
        double I11 = 0.5 * a.square().sum();
        double I12 = 0.5 * (a * b).sum();
        double I22 = 0.5 * b.square().sum();
        double denom_cs = I11 * I22;
        double one_minus_rho2 = (denom_cs > 0.0) ? (1.0 - (I12 * I12) / denom_cs) : 0.0;
        if (one_minus_rho2 > 1e-10 && I11 > 0.0 && I22 > 0.0) {
          double detI = denom_cs * one_minus_rho2;
          wald_stat[j] = detI / I22;
          wald_ident[j] = true;
        } else {
          wald_stat[j] = NA_REAL;
          wald_ident[j] = false;
        }
      }
    }
  }

  return Rcpp::List::create(
      Rcpp::Named("var_exp") = var_exp,
      Rcpp::Named("lrt") = lrt_stat,
      Rcpp::Named("pval_rlrt") = pval_rlrt,
      Rcpp::Named("wald") = wald_stat,
      Rcpp::Named("wald_identifiable") = wald_ident,
      Rcpp::Named("sg2") = sg2_vec,
      Rcpp::Named("se2") = se2_vec,
      Rcpp::Named("ok") = ok_vec,
      Rcpp::Named("n_rlrt_sim") = static_cast<int>(null_rlrt.size()));
}

// Backward-compatible exact single-component reml() wrapper
// [[Rcpp::export]]
std::vector<Eigen::MatrixXd> reml(
    Eigen::VectorXd start,
    Eigen::MatrixXd &X,
    Eigen::VectorXd &y,
    std::vector<Eigen::MatrixXd> &Z,
    int maxiter,
    Eigen::MatrixXd &S) {
  const int n = X.rows();
  if (n < 2) Rcpp::stop("reml(): X must have at least 2 rows.");
  if (y.size() != n) {
    Rcpp::stop("reml(): length(y) must match nrow(X).");
  }
  if (Z.size() != 1) {
    Rcpp::stop("MeDuSA v2.0 reml() supports exactly 1 random-effect matrix in Z (got %d).", static_cast<int>(Z.size()));
  }
  const MatrixXd &Z0 = Z[0];
  if (Z0.rows() != n || Z0.cols() == 0) {
    Rcpp::stop("reml(): Z[[1]] must have nrow(X) rows and >= 1 column.");
  }
  const int c_n = Z0.cols();
  if (S.rows() != c_n || S.cols() != c_n) {
    Rcpp::stop("reml(): S must be a %d x %d square matrix matching ncol(Z[[1]]).", c_n, c_n);
  }
  if ((S - S.transpose()).norm() > 1e-8 * std::max(S.norm(), 1.0)) {
    Rcpp::stop("reml(): S must be symmetric.");
  }

  MatrixXd S_sym = 0.5 * (S + S.transpose());
  MatrixXd A = (Z0 * S_sym * Z0.transpose()) / static_cast<double>(c_n);
  A = (0.5 * (A + A.transpose())).eval();
  SelfAdjointEigenSolver<MatrixXd> es(A);
  if (es.info() != Eigen::Success) {
    Rcpp::stop("reml(): eigendecomposition of Z S Z^T / c failed.");
  }
  VectorXd lam = es.eigenvalues();
  MatrixXd U = es.eigenvectors();

  MatrixXd X_t = U.transpose() * X;
  VectorXd y_t = U.transpose() * y;
  auto ec = medusa_internal::build_error_contrast_space(X_t, lam);
  if (!ec.valid) {
    Rcpp::stop("reml(): invalid design or covariance (requires G > rank(X) and PSD A).");
  }
  ArrayXd z2 = (ec.QW.transpose() * y_t).array().square();
  auto fit = medusa_internal::fit_reml_from_z2(z2, ec.mu.array(), ec.scale_A, ec.true_mean_lam, ec.logdet_XtX, y_t.squaredNorm());
  if (!fit.ok) {
    Rcpp::stop("reml(): optimization failed (e.g. zero residual norm).");
  }

  VectorXd lam_pos = lam.cwiseMax(0.0);
  ArrayXd v_full = fit.sg2 * lam_pos.array() + fit.se2;
  double v_max = v_full.maxCoeff();
  double v_floor = (v_max > 0.0) ? (1e-12 * v_max) : 0.0;
  // Invert positive variances without absolute 1e-30 cutoff; regularize exact-zero directions at h2=1 boundary
  // so legacy callers forming X^T Vi X stay nonsingular
  ArrayXd v_reg = (v_full > 0.0).select(v_full, v_floor);
  ArrayXd inv_v = (v_reg > 0.0).select(1.0 / v_reg, 0.0);
  MatrixXd Vi = U * inv_v.matrix().asDiagonal() * U.transpose();

  MatrixXd varcmp(2, 1);
  varcmp(0, 0) = fit.sg2;
  varcmp(1, 0) = fit.se2;
  MatrixXd LogL(1, 1);
  LogL(0, 0) = fit.logL;

  std::vector<MatrixXd> results(3);
  results[0] = Vi;
  results[1] = varcmp;
  results[2] = LogL;
  return results;
}
