# Extracted from test-missing.R:68

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "jaba.rcpp", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
na_2pl <- function() {
  d <- sim_2pl(N = 40, J = 5)
  full <- d
  gone <- c(3, 50, 51, 120, 200)
  d$y[gone] <- NA
  d2 <- d
  for (v in c("y", "log_t", "person", "item")) d2[[v]] <- d2[[v]][-gone]
  list(with = d, without = d2)
}

# test -------------------------------------------------------------------------
m <- jaba.graph::jaba_model({
    mu ~ normal(0, 1, dim = 2)
    Y ~ multi_normal(mu, cov = S, observed = TRUE)
  })
S <- matrix(c(1, 0.4, 0.4, 2), 2)
Y <- matrix(c(0.1, 1, NA, 0.3, -1, 0.7, NA, 2), 4)
expect_message(cm <- cond_model(m, list(Y = Y, S = S)), "1 of 4")
