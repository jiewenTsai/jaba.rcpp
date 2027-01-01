// libjaba: the C++ core shared by the jaba ecosystem (header-only).
// The core headers depend only on the standard library; random numbers and normal distribution functions come from a
// backend (R uses libjaba/backend_r.hpp).
// libjaba/mvn.hpp also needs Armadillo: include RcppArmadillo.h or armadillo before using it.
#ifndef LIBJABA_HPP
#define LIBJABA_HPP

#define LIBJABA_VERSION "0.4.0"

#include "math.hpp"
#include "rng.hpp"
#include "ordinal.hpp"
#include "esf.hpp"
#include "dist.hpp"
#include "math_pure.hpp"
#include "backend_stream.hpp"

#endif
