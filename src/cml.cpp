// Value, gradient and information matrix of the conditional likelihood (Rasch family): the multithreaded scheduling layer
// (the core algorithm is in libjaba/esf.hpp).
// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include "libjaba/esf.hpp"
#include <algorithm>
#include <cstddef>
#include <vector>

namespace {

struct CmlWorker : public RcppParallel::Worker {
  const std::vector<libjaba::EsfPattern>& pat;
  const std::vector<double>& tau;  // J x (L + 1), row-major
  const int L;
  const bool hess;
  const std::size_t offset;
  std::vector<libjaba::EsfPatternOut>& out;

  CmlWorker(const std::vector<libjaba::EsfPattern>& pat_, const std::vector<double>& tau_, int L_, bool hess_,
            std::size_t offset_, std::vector<libjaba::EsfPatternOut>& out_)
      : pat(pat_), tau(tau_), L(L_), hess(hess_), offset(offset_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t g = begin; g < end; ++g) {
      libjaba::esf_pattern_score(pat[offset + g], tau.data(), L, hess, out[g]);
    }
  }
};

}  // namespace

// delta and m are J x L. Returns the value, the gradient (J x L) and the information matrix (JL x JL, index i + l J, the
// same as a flattened matrix in R)
// [[Rcpp::export(.cml_score)]]
Rcpp::List cml_score(const Rcpp::NumericMatrix& delta, const Rcpp::NumericMatrix& m, const Rcpp::List& patterns,
                     const Rcpp::List& counts, bool hess) {
  const int J = delta.nrow(), L = delta.ncol(), K = L + 1;
  std::vector<double> tau(static_cast<std::size_t>(J * K), 0.0);
  double value = 0.0;
  Rcpp::NumericMatrix grad(J, L);
  for (int i = 0; i < J; ++i) {
    for (int l = 0; l < L; ++l) {
      tau[i * K + l + 1] = tau[i * K + l] + delta(i, l);
      value -= delta(i, l) * m(i, l);
      grad(i, l) = -m(i, l);
    }
  }
  std::vector<libjaba::EsfPattern> pat(patterns.size());
  for (R_xlen_t g = 0; g < patterns.size(); ++g) {
    pat[g].items = Rcpp::as<std::vector<int>>(patterns[g]);
    pat[g].n = Rcpp::as<std::vector<double>>(counts[g]);
    if (pat[g].n.size() != pat[g].items.size() * static_cast<std::size_t>(L) + 1) {
      Rcpp::stop("cml_score: counts have the wrong length");
    }
  }
  arma::mat info(hess ? J * L : 0, hess ? J * L : 0, arma::fill::zeros);
  bool ok = true;
  // 64 patterns at a time, then summed in order on a single thread: the memory has an upper limit and the result does not
  // depend on the number of threads
  const std::size_t chunk = 64;
  std::vector<libjaba::EsfPatternOut> out(std::min(chunk, pat.size()));
  for (std::size_t from = 0; from < pat.size() && ok; from += chunk) {
    const std::size_t len = std::min(chunk, pat.size() - from);
    CmlWorker w(pat, tau, L, hess, from, out);
    RcppParallel::parallelFor(0, len, w, 1);
    for (std::size_t g = 0; g < len; ++g) {
      const libjaba::EsfPatternOut& o = out[g];
      if (!o.ok) {
        ok = false;
        break;
      }
      const std::vector<int>& it = pat[from + g].items;
      const std::size_t P = it.size() * static_cast<std::size_t>(L);
      value += o.value;
      for (std::size_t a = 0; a < P; ++a) grad(it[a / L], a % L) += o.grad[a];
      if (hess) {
        for (std::size_t a = 0; a < P; ++a) {
          double* col = info.colptr(it[a / L] + (a % L) * J);
          for (std::size_t b = 0; b < P; ++b) col[it[b / L] + (b % L) * J] += o.info[a * P + b];
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("ok") = ok, Rcpp::Named("value") = value, Rcpp::Named("grad") = grad,
                            Rcpp::Named("info") = info);
}
