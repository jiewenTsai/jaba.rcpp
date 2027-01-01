// Arithmetic of fixed shape over all ECM nodes at once (used by R/nodes.R).
// All inputs are "rows x nodes" matrices (column-major), fused into one loop without temporary matrices.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
#include <cmath>
#include "libjaba/libjaba.hpp"
#include "libjaba/backend_r.hpp"

using B = libjaba::RBackend;
// Multithreaded workers use only the plain C++ distribution functions (libjaba/math_pure.hpp) and do not call Rmath of R
using PM = libjaba::PureMath;

// Expected contribution of a logit child declaration to a normal block, for each row summed over all nodes:
// eta = c0 + c1 x, omega = PG mean size tanh(eta / 2) / (2 eta),
// prec_row = sum_q W omega c1^2, num_row = sum_q W c1 ((y - size / 2) - omega c0)
// [[Rcpp::export(.pg_normal_nodes)]]
Rcpp::List pg_normal_nodes(const arma::mat& c0, const arma::mat& c1, const arma::vec& x,
                           const arma::mat& W, const arma::mat& y, const arma::mat& size) {
  const arma::uword n = c0.n_rows, Q = c0.n_cols;
  if (c1.n_rows != n || c1.n_cols != Q || x.n_elem != n || W.n_rows != n || W.n_cols != Q ||
      y.n_rows != n || y.n_cols != Q || size.n_rows != n || size.n_cols != Q) {
    Rcpp::stop("pg_normal_nodes: incompatible dimensions");
  }
  arma::vec prec(n, arma::fill::zeros), num(n, arma::fill::zeros);
  for (arma::uword q = 0; q < Q; ++q) {
    for (arma::uword i = 0; i < n; ++i) {
      const double a = c0(i, q), b = c1(i, q), w = W(i, q), s = size(i, q);
      // Nodes with a very small posterior weight (the weights of a person sum to 1) are skipped; the effect is below floating
      // point precision
      if (std::fabs(w) < 1e-14 || b == 0.0) continue;
      const double eta = a + b * x(i);
      const double omega = libjaba::pg_mean(eta, s);
      prec(i) += w * omega * b * b;
      num(i) += w * b * ((y(i, q) - s / 2.0) - omega * a);
    }
  }
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// Logit likelihood lchoose(size, x) + x eta - size softplus(eta), elementwise
// [[Rcpp::export(.logit_loglik_nodes)]]
arma::mat logit_loglik_nodes(const arma::mat& x, const arma::mat& eta, const arma::mat& size) {
  if (x.n_rows != eta.n_rows || x.n_cols != eta.n_cols || size.n_rows != eta.n_rows || size.n_cols != eta.n_cols) {
    Rcpp::stop("logit_loglik_nodes: incompatible dimensions");
  }
  arma::mat out(eta.n_rows, eta.n_cols);
  for (arma::uword j = 0; j < eta.n_elem; ++j) {
    const double e = eta(j), s = size(j), y = x(j);
    const double softplus = libjaba::softplus(e);
    const double lc = (s == 1.0) ? 0.0 : R::lchoose(s, y);
    out(j) = lc + y * e - s * softplus;
  }
  return out;
}

// Log probability of the chosen category of a polytomous item, each row r and each node q (eta is n x Q, cut and disc are
// n x L).
// type 0: partial credit (PCM / GPCM / TPPCM), log P(k) = sum_{h<k} disc_h (eta - cut_h) - logsumexp
// type 1: cumulative logit, type 2: cumulative probit, P(k) = F(cut_k - eta) - F(cut_{k-1} - eta)
// x is the category 1..L+1; an invalid one gives -Inf
// [[Rcpp::export(".ordinal_loglik_nodes")]]
arma::mat ordinal_loglik_nodes(int type, const arma::mat& eta, const arma::mat& cut, const arma::mat& disc,
                               const arma::vec& x) {
  const arma::uword n = eta.n_rows, Q = eta.n_cols, L = cut.n_cols;
  if (cut.n_rows != n || x.n_elem != n || disc.n_elem == 0) Rcpp::stop("ordinal_loglik_nodes: incompatible dimensions");
  const bool disc_full = disc.n_cols == L && disc.n_rows == n;
  const bool disc_row = disc.n_cols == 1 && disc.n_rows == n;
  const long ds = disc.n_cols == L ? (long) disc.n_rows : 0;
  arma::mat out(n, Q);
  const double ninf = -std::numeric_limits<double>::infinity();
  for (arma::uword r = 0; r < n; r++) {
    const double xr = x[r];
    const int k = (int) xr;
    if (!std::isfinite(xr) || xr != (double) k || k < 1 || k > (int) L + 1) {
      out.row(r).fill(ninf);
      continue;
    }
    const double* dr = disc_full || disc_row ? &disc(r, 0) : &disc(0, 0);
    for (arma::uword q = 0; q < Q; q++) {
      out(r, q) = libjaba::ordinal_logp<B>(type, eta(r, q), &cut(r, 0), (long) n, dr, ds, (int) L, k);
    }
  }
  return out;
}

// Conditional likelihood (Rasch family): log CL = -sum(delta * m) - sum_g sum_r n_gr log gamma_gr.
// delta holds the step parameters, J x L; m[i, l] is the number of persons with a score >= l on item i. gamma_g is the
// elementary symmetric function of response pattern g (a set of items): the product of the item polynomials
// sum_k exp(-tau_ik) z^k, tau_ik = delta_i1 + ... + delta_ik.
// The convolution is done on the log scale to avoid overflow
// [[Rcpp::export(.cml_loglik)]]
double cml_loglik(Rcpp::NumericMatrix delta, Rcpp::NumericMatrix m, Rcpp::List patterns, Rcpp::List counts) {
  const int J = delta.nrow(), L = delta.ncol();
  std::vector<double> le;
  double out = libjaba::cml_prepare(&delta[0], &m[0], J, L, le);
  for (int g = 0; g < patterns.size(); g++) {
    Rcpp::IntegerVector items = patterns[g];
    Rcpp::NumericVector n = counts[g];
    std::vector<double> lg = libjaba::log_esf(le.data(), L, items.begin(), items.size());
    for (int r = 0; r < n.size(); r++) if (n[r] > 0) out -= n[r] * lg[r];
  }
  return out;
}

// ---- Fused core for affine integrated variables ------------------------------------------
//
// The linear predictor is affine in the integrated variables: eta(r, q) = g0[r] + sum_d G(r, d) T(u_r, q, d),
// where u_r is the unit that row r reads (counted from 1, NA means that it reads none) and T holds the node values,
// "units x nodes x dimensions".
// R evaluates g0 and G by row (1 + D evaluations, no expansion over the nodes); here the likelihood is computed row by
// row and node by node, without a temporary "rows x nodes" matrix.

static inline double affine_eta(const arma::vec& g0, const arma::mat& G, const arma::cube& T,
                                arma::uword r, arma::uword u, arma::uword q) {
  double e = g0[r];
  const arma::uword ut = T.n_rows == 1 ? 0 : u;  // shared grid: T has only one row
  for (arma::uword d = 0; d < G.n_cols; ++d) e += G(r, d) * T(ut, q, d);
  return e;
}

// kind 0: logit binomial (a1 = size); 1: binary probit; 2: normal (a1 = standard deviation, a2 = constant added to each
// row, −log y for the lognormal); 3: ordinal and partial credit (otype, cut, disc as in .ordinal_loglik_nodes);
// 4: nominal logit (D = 1, cut is the constant term of z and disc its slope in the integrated variable, both n x K).
// When W has rows, it returns sum_q W(u, q) ll(r, q) for each row (n_rows x 1), otherwise the log-likelihood of each unit
// (n_units x Q).
//
// Multithreading (RcppParallel): the weighted mode splits the rows among the threads, the unit mode the nodes (columns).
// Each thread writes only its own rows or columns and sums in the same order as a single thread, so the result does not
// depend on the number of threads (bitwise identical). The threads use only mathematical functions and touch no R object.
struct AffineLL : public RcppParallel::Worker {
  int kind, otype;
  const arma::vec &y, &g0, &a1, &a2;
  const arma::mat &G, &cut, &disc, &W;
  const int* unit;
  const arma::cube& T;
  arma::mat& out;
  // Constants of each row, computed in advance
  std::vector<double> lc, sd, add;
  std::vector<int> k;
  std::vector<char> bad;
  arma::uword n, Q, L;
  bool weighted, disc_full, disc_row;
  const double* freq;  // frequency of each row (merged rows), nullptr when there is none

  AffineLL(int kind_, const arma::vec& y_, const arma::vec& g0_, const arma::mat& G_, const int* unit_,
           const arma::cube& T_, const arma::vec& a1_, const arma::vec& a2_, int otype_, const arma::mat& cut_,
           const arma::mat& disc_, const arma::mat& W_, arma::mat& out_, const double* freq_)
      : kind(kind_), otype(otype_), y(y_), g0(g0_), a1(a1_), a2(a2_), G(G_), cut(cut_), disc(disc_), W(W_),
        unit(unit_), T(T_), out(out_), freq(freq_) {
    n = y.n_elem;
    Q = T.n_cols;
    L = cut.n_cols;
    weighted = W.n_rows > 0;
    disc_full = disc.n_cols == L && disc.n_rows == n;
    disc_row = disc.n_cols == 1 && disc.n_rows == n;
    lc.assign(n, 0.0);
    sd.assign(n, 0.0);
    add.assign(n, 0.0);
    k.assign(n, 0);
    bad.assign(n, 0);
    for (arma::uword r = 0; r < n; ++r) {
      const double yr = y[r];
      if (kind == 0) {
        const double s = a1[a1.n_elem == 1 ? 0 : r];
        lc[r] = (s == 1.0) ? 0.0 : R::lchoose(s, yr);
      } else if (kind == 2) {
        sd[r] = a1[a1.n_elem == 1 ? 0 : r];
        add[r] = a2.n_elem == 0 ? 0.0 : a2[a2.n_elem == 1 ? 0 : r];
      } else if (kind == 3 || kind == 4) {
        const arma::uword K = kind == 3 ? L + 1 : L;
        k[r] = (int) yr;
        bad[r] = !std::isfinite(yr) || yr != (double) k[r] || k[r] < 1 || k[r] > (int) K;
      }
    }
  }

  inline double ll(arma::uword r, arma::uword u, arma::uword q) const {
    if (bad[r]) return libjaba::neg_inf;
    if (kind == 4) {
      const double t = T(T.n_rows == 1 ? 0 : u, q, 0);
      double m = libjaba::neg_inf;
      for (arma::uword j = 0; j < L; ++j) m = std::max(m, cut(r, j) + disc(r, j) * t);
      if (!std::isfinite(m)) return libjaba::neg_inf;
      double se = 0.0;
      for (arma::uword j = 0; j < L; ++j) se += std::exp(cut(r, j) + disc(r, j) * t - m);
      return cut(r, k[r] - 1) + disc(r, k[r] - 1) * t - (m + std::log(se));
    }
    const double eta = affine_eta(g0, G, T, r, u, q);
    if (kind == 0) {
      const double s = a1[a1.n_elem == 1 ? 0 : r];
      return libjaba::lpmf_binomial_logit(y[r], s, eta, lc[r]);
    }
    if (kind == 1) return libjaba::lpmf_bernoulli_probit<PM>(y[r], eta);
    if (kind == 2) return libjaba::lpdf_normal(y[r], eta, sd[r]) + add[r];
    const double* dr = disc_full || disc_row ? &disc(r, 0) : &disc(0, 0);
    const long ds = disc.n_cols == L ? (long) disc.n_rows : 0;
    return libjaba::ordinal_logp<PM>(otype, eta, &cut(r, 0), (long) n, dr, ds, (int) L, k[r]);
  }

  void operator()(std::size_t begin, std::size_t end) {
    if (weighted) {
      for (std::size_t r = begin; r < end; ++r) {
        if (unit[r] == NA_INTEGER) continue;
        const arma::uword u = (arma::uword) unit[r] - 1;
        double acc = 0.0;
        for (arma::uword q = 0; q < Q; ++q) {
          const double w = W(u, q);
          if (w == 0.0) continue;
          acc += w * ll(r, u, q);
        }
        out(r, 0) = freq ? freq[r] * acc : acc;
      }
    } else {
      for (std::size_t q = begin; q < end; ++q) {
        for (arma::uword r = 0; r < n; ++r) {
          if (unit[r] == NA_INTEGER) continue;
          const arma::uword u = (arma::uword) unit[r] - 1;
          out(u, q) += freq ? freq[r] * ll(r, u, q) : ll(r, u, q);
        }
      }
    }
  }
};

// [[Rcpp::export(.affine_loglik)]]
arma::mat affine_loglik(int kind, const arma::vec& y, const arma::vec& g0, const arma::mat& G,
                        const Rcpp::IntegerVector& unit, const arma::cube& T, const arma::vec& a1,
                        const arma::vec& a2, int otype, const arma::mat& cut, const arma::mat& disc,
                        const arma::mat& W, int n_units_in, const Rcpp::NumericVector& freq) {
  // When T has only one row it is a grid shared by all units, and n_units_in gives the number of units
  if (T.n_rows == 1 && n_units_in < 0) Rcpp::stop("affine_loglik: invalid n_units_in");
  const arma::uword n = y.n_elem, Q = T.n_cols, n_units = T.n_rows == 1 ? (arma::uword) n_units_in : T.n_rows;
  if ((arma::uword) unit.size() != n || g0.n_elem != n || G.n_rows != n || G.n_cols != T.n_slices) {
    Rcpp::stop("affine_loglik: incompatible dimensions");
  }
  if ((kind == 3 || kind == 4) && cut.n_rows != n) Rcpp::stop("affine_loglik: cut has the wrong row count");
  const bool weighted = W.n_rows > 0;
  if (weighted && (W.n_rows < n_units || W.n_cols != Q)) Rcpp::stop("affine_loglik: W has incompatible dimensions");
  for (arma::uword r = 0; r < n; ++r) {
    if (unit[r] != NA_INTEGER && (unit[r] < 1 || (arma::uword) unit[r] > n_units)) {
      Rcpp::stop("unit index out of range");
    }
  }
  if (freq.size() != 0 && (arma::uword) freq.size() != n) Rcpp::stop("affine_loglik: freq has the wrong length");
  arma::mat out = weighted ? arma::mat(n, 1, arma::fill::zeros) : arma::mat(n_units, Q, arma::fill::zeros);
  AffineLL w(kind, y, g0, G, unit.begin(), T, a1, a2, otype, cut, disc, W, out, freq.size() ? freq.begin() : nullptr);
  if (weighted) RcppParallel::parallelFor(0, n, w, 2048);
  else RcppParallel::parallelFor(0, Q, w, 1);
  return out;
}

// Expected contribution of one child declaration to a normal block (prec and num of each row, summed over all nodes). The
// linear predictor is bilinear in the block variable x and the integrated variables:
// c0 = A + sum_d C_d t_d, c1 = B + sum_d D_d t_d, eta = c0 + c1 x.
// kind 0: logit (a1 = size, PG mean), 1: probit (mean of the truncated normal), 2: normal (y is already on the response
// scale, a1 = standard deviation)
struct AffineNormalPart : public RcppParallel::Worker {
  int kind;
  const arma::vec &A, &Bc, &x, &y, &a1;
  const arma::mat &C, &Dc, &W;
  const int* unit;
  const arma::cube& T;
  arma::vec &prec, &num;
  AffineNormalPart(int kind_, const arma::vec& A_, const arma::vec& Bc_, const arma::mat& C_, const arma::mat& Dc_,
                   const arma::vec& x_, const int* unit_, const arma::cube& T_, const arma::mat& W_, const arma::vec& y_,
                   const arma::vec& a1_, arma::vec& prec_, arma::vec& num_)
      : kind(kind_), A(A_), Bc(Bc_), x(x_), y(y_), a1(a1_), C(C_), Dc(Dc_), W(W_), unit(unit_), T(T_), prec(prec_),
        num(num_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const arma::uword Q = T.n_cols, D = C.n_cols;
    for (std::size_t r = begin; r < end; ++r) {
      if (unit[r] == NA_INTEGER) continue;
      const arma::uword u = (arma::uword) unit[r] - 1;
      const double s = a1[a1.n_elem == 1 ? 0 : r];
      double pr = 0.0, nm = 0.0;
      for (arma::uword q = 0; q < Q; ++q) {
        double c0 = A[r], c1 = Bc[r];
        for (arma::uword d = 0; d < D; ++d) {
          const double t = T(T.n_rows == 1 ? 0 : u, q, d);
          c0 += C(r, d) * t;
          c1 += Dc(r, d) * t;
        }
        const double w = W(u, q);
        if (w == 0.0 || c1 == 0.0) continue;
        if (kind == 0) {
          if (std::fabs(w) < 1e-14) continue;
          const double omega = libjaba::pg_mean(c0 + c1 * x[r], s);
          pr += w * omega * c1 * c1;
          nm += w * c1 * ((y[r] - s / 2.0) - omega * c0);
        } else if (kind == 1) {
          const double z = libjaba::probit_latent_mean<PM>(y[r], c0 + c1 * x[r]);
          pr += w * c1 * c1;
          nm += w * c1 * (z - c0);
        } else {
          const double s2 = s * s;
          pr += w * c1 * c1 / s2;
          nm += w * c1 * (y[r] - c0) / s2;
        }
      }
      prec[r] = pr;
      num[r] = nm;
    }
  }
};

// Expected contribution of one child declaration to a normal block (multithreaded, split by row)
// [[Rcpp::export(.affine_normal_part)]]
Rcpp::List affine_normal_part(int kind, const arma::vec& A, const arma::vec& Bc, const arma::mat& C,
                              const arma::mat& Dc, const arma::vec& x, const Rcpp::IntegerVector& unit,
                              const arma::cube& T, const arma::mat& W, const arma::vec& y, const arma::vec& a1) {
  const arma::uword n = A.n_elem;
  if (Bc.n_elem != n || C.n_rows != n || Dc.n_rows != n || C.n_cols != Dc.n_cols || C.n_cols != T.n_slices ||
      x.n_elem != n || y.n_elem != n || (arma::uword) unit.size() != n || W.n_cols != T.n_cols ||
      (a1.n_elem != 1 && a1.n_elem != n)) {
    Rcpp::stop("affine_normal_part: incompatible dimensions");
  }
  for (arma::uword r = 0; r < n; ++r) {
    if (unit[r] != NA_INTEGER && (unit[r] < 1 || (arma::uword) unit[r] > W.n_rows ||
        (T.n_rows != 1 && (arma::uword) unit[r] > T.n_rows))) {
      Rcpp::stop("affine_normal_part: unit index out of range");
    }
  }
  arma::vec prec(n, arma::fill::zeros), num(n, arma::fill::zeros);
  AffineNormalPart w(kind, A, Bc, C, Dc, x, unit.begin(), T, W, y, a1, prec, num);
  RcppParallel::parallelFor(0, n, w, 1024);
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// Sums by group (groups 1..n, NA skipped), added row by row in order, the same order of summation as
// rowsum(reorder = FALSE)
// [[Rcpp::export(.sum_by)]]
Rcpp::NumericVector sum_by_cpp(const Rcpp::NumericVector& x, const Rcpp::IntegerVector& group, int n) {
  Rcpp::NumericVector out(n);
  const R_xlen_t m = x.size();
  if (group.size() != m) Rcpp::stop("sum_by: x and group differ in length");
  for (R_xlen_t i = 0; i < m; ++i) {
    const int g = group[i];
    if (g == NA_INTEGER) continue;
    if (g < 1 || g > n) Rcpp::stop("sum_by: group out of range");
    out[g - 1] += x[i];
  }
  return out;
}

// ---- Expected value, gradient and Hessian of the categorical likelihood in one pass (Newton CM step of ECM) ------
//
// The category predictors of each row are linear in the integrated variables: z_k(q) = A_k + sum_d B_kd t(u, q, d).
//   partial credit: A_k = D_k g0 - sum_{h<=k} disc_h cut_h, B_kd = D_k G_d, D_k = sum_{h<=k} disc_h
//   nominal logit: A_k = cut_k, B_k1 = disc_k
// Direction j adds h to parameter j of every group; the differences in A and B divided by h are the coefficients of dz_k,
// with no exp to compute again.
//   f_r = sum_q W log p_y, g_rj = sum_q W (dz_yj - m_j),
//   H_rij = sum_q W (sum_k p_k dz_ki dz_kj - m_i m_j), m_j = sum_k p_k dz_kj
// When z is linear in the parameters, H is the negative second derivative; otherwise it is the Fisher information
// (without one term of mean zero), still a positive definite direction
struct CatCoef {
  arma::mat A;   // n × K
  arma::cube B;  // n × K × D
};

static CatCoef cat_coef(int kind, const Rcpp::List& p, arma::uword n) {
  const arma::mat cut = Rcpp::as<arma::mat>(p["cut"]), disc = Rcpp::as<arma::mat>(p["disc"]);
  CatCoef c;
  if (kind == 4) {
    c.A = cut;
    c.B.set_size(n, cut.n_cols, 1);
    c.B.slice(0) = disc;
    return c;
  }
  const arma::vec g0 = Rcpp::as<arma::vec>(p["g0"]);
  const arma::mat G = Rcpp::as<arma::mat>(p["G"]);
  const arma::uword L = cut.n_cols;
  const bool full = disc.n_cols == L && disc.n_rows == n, row = disc.n_cols == 1 && disc.n_rows == n;
  c.A.zeros(n, L + 1);
  c.B.zeros(n, L + 1, G.n_cols);
  arma::vec D(n, arma::fill::zeros), C(n, arma::fill::zeros);
  for (arma::uword h = 0; h < L; ++h) {
    for (arma::uword r = 0; r < n; ++r) {
      const double a = full ? disc(r, h) : (row ? disc(r, 0) : disc(0, disc.n_cols == L ? h : 0));
      D[r] += a;
      C[r] += a * cut(r, h);
      c.A(r, h + 1) = D[r] * g0[r] - C[r];
      for (arma::uword d = 0; d < G.n_cols; ++d) c.B(r, h + 1, d) = D[r] * G(r, d);
    }
  }
  return c;
}

struct AffineScore : public RcppParallel::Worker {
  const CatCoef& c;
  const std::vector<CatCoef>& dc;
  const double *y;
  const int* unit;
  const arma::cube& T;
  const arma::mat& W;
  const bool hess;
  const arma::uword n, Q, K, D, J;
  double* out;  // (1 + J + J(J+1)/2) x n, the quantities of one row are adjacent
  AffineScore(const CatCoef& c_, const std::vector<CatCoef>& dc_, const double* y_, const int* unit_, const arma::cube& T_,
              const arma::mat& W_, bool hess_, double* out_)
      : c(c_), dc(dc_), y(y_), unit(unit_), T(T_), W(W_), hess(hess_), n(c_.A.n_rows), Q(T_.n_cols), K(c_.A.n_cols),
        D(c_.B.n_slices), J(dc_.size()), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const arma::uword P = 1 + J + (hess ? J * (J + 1) / 2 : 0);
    std::vector<double> A(K), B(K * D), dA(K * J), dB(K * D * J), z(K), dz(K * J), m(J);
    for (std::size_t r = begin; r < end; ++r) {
      double* o = out + r * P;
      std::fill_n(o, P, 0.0);
      if (unit[r] == NA_INTEGER) continue;
      const arma::uword u = (arma::uword) unit[r] - 1, ut = T.n_rows == 1 ? 0 : u;
      const double yr = y[r];
      if (!std::isfinite(yr) || yr != std::floor(yr) || yr < 1 || yr > (double) K) { o[0] = libjaba::neg_inf; continue; }
      const arma::uword ky = (arma::uword) yr - 1;
      for (arma::uword k = 0; k < K; ++k) {
        A[k] = c.A(r, k);
        for (arma::uword d = 0; d < D; ++d) B[k + K * d] = c.B(r, k, d);
        for (arma::uword j = 0; j < J; ++j) {
          dA[k + K * j] = dc[j].A(r, k);
          for (arma::uword d = 0; d < D; ++d) dB[k + K * (d + D * j)] = dc[j].B(r, k, d);
        }
      }
      for (arma::uword q = 0; q < Q; ++q) {
        const double w = W(u, q);
        if (w == 0.0) continue;
        double top = libjaba::neg_inf, s = 0.0;
        for (arma::uword k = 0; k < K; ++k) {
          z[k] = A[k];
          for (arma::uword d = 0; d < D; ++d) z[k] += B[k + K * d] * T(ut, q, d);
          top = std::max(top, z[k]);
        }
        if (!std::isfinite(top)) { o[0] = libjaba::neg_inf; continue; }
        const double zy = z[ky];
        for (arma::uword k = 0; k < K; ++k) s += (z[k] = std::exp(z[k] - top));
        o[0] += w * (zy - top - std::log(s));
        if (J == 0) continue;
        for (arma::uword k = 0; k < K; ++k) z[k] /= s;
        for (arma::uword j = 0; j < J; ++j) {
          m[j] = 0.0;
          for (arma::uword k = 0; k < K; ++k) {
            double v = dA[k + K * j];
            for (arma::uword d = 0; d < D; ++d) v += dB[k + K * (d + D * j)] * T(ut, q, d);
            dz[k + K * j] = v;
            m[j] += z[k] * v;
          }
          o[1 + j] += w * (dz[ky + K * j] - m[j]);
        }
        if (!hess) continue;
        double* H = o + 1 + J;
        for (arma::uword i = 0; i < J; ++i) for (arma::uword j = 0; j <= i; ++j, ++H) {
          double v = 0.0;
          for (arma::uword k = 0; k < K; ++k) v += z[k] * dz[k + K * i] * dz[k + K * j];
          *H += w * (v - m[i] * m[j]);
        }
      }
    }
  }
};

// Version for the cumulative models: the upper and lower cutpoints of each row minus eta are linear in the integrated
// variables,
//   b(q) = b0 - sum_d G_d t_d, a(q) = a0 - sum_d G_d t_d, and the derivative in direction j is linear as well
struct CumScore : public RcppParallel::Worker {
  const bool logit;
  const arma::vec& g0;
  const arma::mat &G, &cut;
  const std::vector<arma::vec>& dg0;
  const std::vector<arma::mat>&dG, &dcut;
  const double* y;
  const int* unit;
  const arma::cube& T;
  const arma::mat& W;
  const bool hess;
  const arma::uword Q, L, D, J;
  double* out;
  CumScore(int kind, const arma::vec& g0_, const arma::mat& G_, const arma::mat& cut_, const std::vector<arma::vec>& dg0_,
           const std::vector<arma::mat>& dG_, const std::vector<arma::mat>& dcut_, const double* y_, const int* unit_,
           const arma::cube& T_, const arma::mat& W_, bool hess_, double* out_)
      : logit(kind == 5), g0(g0_), G(G_), cut(cut_), dg0(dg0_), dG(dG_), dcut(dcut_), y(y_), unit(unit_), T(T_), W(W_),
        hess(hess_), Q(T_.n_cols), L(cut_.n_cols), D(G_.n_cols), J(dg0_.size()), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const arma::uword P = 1 + J + (hess ? J * (J + 1) / 2 : 0);
    std::vector<double> da(J), db(J);
    for (std::size_t r = begin; r < end; ++r) {
      double* o = out + r * P;
      std::fill_n(o, P, 0.0);
      if (unit[r] == NA_INTEGER) continue;
      const arma::uword u = (arma::uword) unit[r] - 1, ut = T.n_rows == 1 ? 0 : u;
      const double yr = y[r];
      if (!std::isfinite(yr) || yr != std::floor(yr) || yr < 1 || yr > (double) (L + 1)) { o[0] = libjaba::neg_inf; continue; }
      const arma::uword k = (arma::uword) yr;
      const bool ha = k > 1, hb = k <= L;
      for (arma::uword q = 0; q < Q; ++q) {
        const double w = W(u, q);
        if (w == 0.0) continue;
        double eta = g0[r];
        for (arma::uword d = 0; d < D; ++d) eta += G(r, d) * T(ut, q, d);
        const libjaba::CumTerms t = libjaba::cum_terms<PM>(logit, ha, hb, ha ? cut(r, k - 2) - eta : 0.0, hb ? cut(r, k - 1) - eta : 0.0);
        o[0] += w * t.logp;
        for (arma::uword j = 0; j < J; ++j) {
          double de = dg0[j][r];
          for (arma::uword d = 0; d < D; ++d) de += dG[j](r, d) * T(ut, q, d);
          da[j] = ha ? dcut[j](r, k - 2) - de : 0.0;
          db[j] = hb ? dcut[j](r, k - 1) - de : 0.0;
          o[1 + j] += w * (t.sa * da[j] + t.sb * db[j]);
        }
        if (!hess) continue;
        double* H = o + 1 + J;
        for (arma::uword i = 0; i < J; ++i) for (arma::uword j = 0; j <= i; ++j, ++H) {
          *H -= w * (t.haa * da[i] * da[j] + t.hbb * db[i] * db[j] + t.hab * (da[i] * db[j] + db[i] * da[j]));
        }
      }
    }
  }
};

// Returns n_group x (1 + J + J(J+1)/2): expected log-likelihood, gradient, lower triangle of the negative Hessian (row by
// row)
// [[Rcpp::export(.affine_score)]]
Rcpp::NumericMatrix affine_score(int kind, const arma::vec& y, const Rcpp::List& base, const Rcpp::List& moved, double h,
                                 const Rcpp::IntegerVector& unit, const arma::cube& T, const arma::mat& W, bool hess,
                                 const Rcpp::IntegerVector& group, int n_group,
                                 const Rcpp::NumericVector& freq) {
  const arma::uword n = y.n_elem, J = moved.size();
  if ((arma::uword) unit.size() != n || (arma::uword) group.size() != n) Rcpp::stop("affine_score: lengths differ");
  if (freq.size() != 0 && (arma::uword) freq.size() != n) Rcpp::stop("affine_score: freq has the wrong length");
  if (W.n_cols != T.n_cols) Rcpp::stop("affine_score: W and T differ in node count");
  for (arma::uword r = 0; r < n; ++r) {
    if (unit[r] != NA_INTEGER && (unit[r] < 1 || (arma::uword) unit[r] > W.n_rows ||
        (T.n_rows != 1 && (arma::uword) unit[r] > T.n_rows))) {
      Rcpp::stop("unit index out of range");
    }
  }
  const arma::uword P = 1 + J + (hess ? J * (J + 1) / 2 : 0);
  std::vector<double> rows(n * P);
  CatCoef c;
  std::vector<CatCoef> dc;
  if (kind >= 5) {
    const arma::vec g0 = Rcpp::as<arma::vec>(base["g0"]);
    const arma::mat G = Rcpp::as<arma::mat>(base["G"]), cut = Rcpp::as<arma::mat>(base["cut"]);
    std::vector<arma::vec> dg0;
    std::vector<arma::mat> dG, dcut;
    for (arma::uword j = 0; j < J; ++j) {
      const Rcpp::List mj = moved[j];
      dg0.push_back((Rcpp::as<arma::vec>(mj["g0"]) - g0) / h);
      dG.push_back((Rcpp::as<arma::mat>(mj["G"]) - G) / h);
      dcut.push_back((Rcpp::as<arma::mat>(mj["cut"]) - cut) / h);
    }
    CumScore w(kind, g0, G, cut, dg0, dG, dcut, y.memptr(), unit.begin(), T, W, hess, rows.data());
    RcppParallel::parallelFor(0, n, w, 1024);
  } else {
  c = cat_coef(kind, base, n);
  for (arma::uword j = 0; j < J; ++j) {
    dc.push_back(cat_coef(kind, moved[j], n));
    dc[j].A = (dc[j].A - c.A) / h;
    dc[j].B = (dc[j].B - c.B) / h;
  }
  AffineScore w(c, dc, y.memptr(), unit.begin(), T, W, hess, rows.data());
  RcppParallel::parallelFor(0, n, w, 1024);
  }
  Rcpp::NumericMatrix out(n_group, P);
  for (arma::uword r = 0; r < n; ++r) {
    const int g = group[r];
    if (g == NA_INTEGER) continue;
    if (g < 1 || g > n_group) Rcpp::stop("affine_score: group out of range");
    const double f = freq.size() ? freq[r] : 1.0;
    for (arma::uword p = 0; p < P; ++p) out(g - 1, p) += f * rows[r * P + p];
  }
  return out;
}
