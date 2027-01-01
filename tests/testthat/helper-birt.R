# Values of birtRcpp 0.3.0 (fixtures/birt_*.rds, made by data-raw/birt_fixtures.R) and the matching jaba models.
#
#   birt_ref("ecm")                 reads one file: data, ecm, quantile, tests, gibbs, vi
#   birt_data("null")               simulated data in long format, ready for cond_model()
#   birt_model("null", ...)         a built-in model of birtRcpp written as a jaba model, with the default priors of
#                                   rtirt_priors()
#   birt_long(500, 100)             data with many items, made again as used for birt_ref("ecm")$long
#
# Models: irt (ability regressed on x), null (ability and speed correlated), latreg (both regressed on x), latent (speed
# on ability and x), cross (time on ability, with a rho for each item).
# The speed variance can be fixed in null, latreg and cross. Parameters: a, b, lam, s2, b1, b2, cc, v, rho (explained in
# the file in data-raw).
# The names in birt_ref("ecm") are "model_2pl or 1pl_free, fixed or map"; those in quantile are
# "model_type_speed variance_quantile".

birt_ref <- function(name) readRDS(test_path("fixtures", paste0("birt_", name, ".rds")))

birt_long_format <- function(Y, lt = NULL, x = NULL) {
  N <- nrow(Y)
  J <- ncol(Y)
  d <- list(N = N, J = J, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), y = as.vector(Y))
  if (!is.null(lt)) d$lt <- as.vector(lt)
  if (!is.null(x)) d$x <- x
  d
}

birt_data <- function(w) {
  s <- birt_ref("data")[[w]]
  birt_long_format(s$Y, s$lt, s$x)
}

# sim_para() and sim_data() (model = "null") of birtRcpp, written again with the same order of random numbers
birt_long <- function(N = 500, J = 100, seed = 11) {
  set.seed(seed)
  z <- matrix(stats::rnorm(2 * N), N)
  a <- abs(stats::rnorm(J, 1, 0.2))
  b <- stats::rnorm(J, 0, 0.5)
  s2 <- stats::rlnorm(J, log(0.3), 0.2)
  lam <- stats::rnorm(J, 4, 0.2)
  cv <- 0.3 * sqrt(0.3)
  person <- z %*% chol(matrix(c(1, cv, cv, 0.3), 2))
  p <- stats::plogis(outer(person[, 1], a) - matrix(a * b, N, J, byrow = TRUE))
  Y <- matrix(stats::rbinom(N * J, 1, p), N)
  lt <- matrix(lam, N, J, byrow = TRUE) - person[, 2] + matrix(stats::rnorm(N * J), N) * matrix(sqrt(s2), N, J, byrow = TRUE)
  birt_long_format(Y, lt)
}

# type = "1pl" has no a. speed = "fixed": the variance of speed is 1 (cc of null and latreg is then the correlation).
# quantile: the log time of cross and the speed of latent become ALD, with s2 or v as its scale
# flat = TRUE: flat priors for the regression coefficients and the speed variance (ecm(prior = "map") of birtRcpp has
# priors only for the item parameters)
birt_model <- function(w, type = "2pl", speed = "free", quantile = NULL, flat = FALSE) {
  fixed <- speed == "fixed"
  uses <- \(...) w %in% c(...)
  coef_prior <- \(v) bquote(.(as.name(v)) ~ normal(0, .(if (flat) 1000 else 1)))
  terms <- list(
    if (type == "2pl") quote(a ~ normal(1, 1, dim = J, lower = 0)),
    quote(b ~ normal(0, 3, dim = J)),
    if (!uses("irt")) quote(lam ~ normal(0, 10, dim = J)),
    if (!uses("irt")) quote(s2 ~ half_t_var(3, 1, dim = J)),
    if (uses("irt", "latreg")) coef_prior("b1"),
    if (uses("latreg", "latent")) coef_prior("b2"),
    if (uses("null", "latreg", "latent")) if (fixed) quote(cc ~ uniform(-1, 1)) else coef_prior("cc"),
    if (uses("cross")) quote(rho ~ normal(0, 1, dim = J)),
    if (!uses("irt") && !fixed) if (flat) quote(v ~ uniform(0, 1000)) else quote(v ~ half_t_var(3, 1)),
    if (uses("irt", "latreg")) quote(theta ~ normal(b1 * x, 1, dim = N) |> quadrature()) else
      quote(theta ~ normal(0, 1, dim = N) |> quadrature())
  )
  if (!uses("irt")) {
    mean <- switch(w, null = quote(cc * theta), latreg = quote(b2 * x + cc * (theta - b1 * x)), latent = quote(b2 * x + cc * theta),
      cross = 0)
    sd <- if (!fixed) quote(sqrt(v)) else if (uses("cross")) 1 else quote(sqrt(1 - cc^2))
    speed_prior <- if (uses("latent") && !is.null(quantile)) bquote(asymmetric_laplace(.(mean), v, .(quantile), dim = N)) else
      bquote(normal(.(mean), .(sd), dim = N))
    terms <- c(terms, bquote(zeta ~ quadrature(.(speed_prior))))
  }
  terms <- c(terms, if (type == "2pl") quote(y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)) else
    quote(y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)))
  if (!uses("irt")) {
    mean <- if (uses("cross")) quote(lam[item] - zeta[person] - rho[item] * theta[person]) else quote(lam[item] - zeta[person])
    terms <- c(terms, if (uses("cross") && !is.null(quantile)) bquote(lt ~ asymmetric_laplace(.(mean), s2[item], .(quantile), observed = TRUE)) else
      bquote(lt ~ normal(.(mean), sqrt(s2[item]), observed = TRUE)))
  }
  body <- as.call(c(as.name("{"), Filter(Negate(is.null), terms)))
  eval(bquote(jaba.graph::jaba_model(.(body))))
}

# Turns one entry of birt_ref("ecm") into starting values for cond_ecm(init = ), or into values to compare with
birt_values <- function(ref, cm) ref$values[intersect(names(ref$values), cm$est_vars)]
