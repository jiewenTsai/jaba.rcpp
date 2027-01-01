// When a step of the user (R/own_step.R) calls target() from C++, the state of the random numbers is on the C++ side and
// .Random.seed of R is old. Every Rcpp function reads .Random.seed again on entry, so as soon as target() calls a
// compiled likelihood, the next random numbers of the user would repeat.
// While target() is computed, Rcpp may not read or write the state of the random numbers
#include <Rcpp.h>

// [[Rcpp::export(name = ".hold_rng", rng = false)]]
void hold_rng(bool on) {
  if (on) Rcpp::internal::beginSuspendRNGSynchronization(); else Rcpp::internal::endSuspendRNGSynchronization();
}
