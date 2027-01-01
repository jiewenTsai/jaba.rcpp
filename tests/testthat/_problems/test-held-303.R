# Extracted from test-held.R:303

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "jaba.rcpp", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
held_model <- function(as_data) {
  eval(bquote(jaba.graph::jaba_model({
    mu ~ normal(0, 2)
    s2 ~ inv_gamma(3, 2)
    b ~ normal(mu, sqrt(s2), dim = J) |> fix(fb, as_data = .(as_data))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })))
}
held_data <- local({
  set.seed(12)
  N <- 60
  J <- 5
  b <- c(-1, -0.4, 0.1, 0.6, 1.4)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(N = N, J = J, person = person, item = item, y = stats::rbinom(N * J, 1, stats::plogis(stats::rnorm(N)[person] - b[item])),
    fb = c(-1, NA, NA, 0.6, NA))
})
held_marginal <- function(b, d = held_data) {
  Y <- matrix(d$y, d$N)
  sum(vapply(seq_len(d$N), \(i) log(stats::integrate(\(t) vapply(t, \(x) prod(stats::dbinom(Y[i, ], 1, stats::plogis(x - b))) * stats::dnorm(x), 0),
    -9, 9, rel.tol = 1e-10)$value), 0))
}
log_ig <- function(x, shape, rate) shape * log(rate) - lgamma(shape) - (shape + 1) * log(x) - rate / x
quiet <- function(x) suppressWarnings(suppressMessages(x))

# test -------------------------------------------------------------------------
set.seed(11)
z <- rep(1:2, each = 15)
d <- list(N = 30, a = c(1, 1), cc = c(2, 1, 1), y = NULL, zf = replace(rep(NA, 30), c(1:6, 16:18), c(rep(1, 6), rep(2, 3))),
    pf = rbind(c(0.6, 0.3, 0.1), NA))
d$y <- vapply(z, \(k) sample(3, 1, prob = rbind(c(0.6, 0.3, 0.1), c(0.1, 0.2, 0.7))[k, ]), 1L)
for (as_data in c(FALSE, TRUE)) {
    m <- eval(bquote(jaba.graph::jaba_model({
      w ~ dirichlet(a)
      p ~ dirichlet(cc, dim = 2) |> fix(pf, as_data = .(as_data))
      z ~ categorical(w, dim = N) |> fix(zf, as_data = .(as_data))
      y ~ categorical(p[z, ], observed = TRUE)
    })))
    cm <- cond_model(m, d)
    plan <- cond_plan(cm)
    v <- cm$values
    v$z[] <- z
    counts <- tabulate(if (as_data) z else z[is.na(d$zf)], 2)
    expect_equal(as.numeric(dirichlet_conditional(cm, plan$w, v)), 1 + counts)
    expect_equal(as.numeric(dirichlet_conditional(cm, plan$p, v))[c(2, 4, 6)], d$cc + tabulate(d$y[z == 2], 3))
    expect_lt(max(abs(cond_check_conditionals(cm))), 1e-8)
    g <- quiet(cond_gibbs(cm, n_iter = 20, n_burn = 5))
    expect_equal(unname(g$draws[4, c("p[1,1]", "p[1,2]", "p[1,3]")]), c(0.6, 0.3, 0.1))
  }
