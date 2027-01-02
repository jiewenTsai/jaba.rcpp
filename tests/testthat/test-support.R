# Support table: forms that are not in the table stop in cond_model(), and the message has the user's variable name and
# what to do instead

expect_refused <- function(model, data, ...) {
  for (pattern in c(...)) expect_error(suppressMessages(cond_model(model, data)), pattern)
}

test_that("what the engines cannot compute stops in cond_model() with the user's names", {
  y <- c(0.3, -0.2, 1.1, 0.4)
  g <- c(1, 2, 1, 2)
  M <- jaba.graph::jaba_model
  expect_refused(M({ slope ~ normal(0, 1) |> cut(); y ~ normal(slope, 1) |> manifest() }), list(y = y), "`slope`|`a`", "cut_from")
  expect_refused(M({ b ~ normal(0, 1, dim = 2) |> tie(c(1, 1)); y ~ normal(b[g], 1) |> manifest() }), list(y = y, g = g), "`b`", "tie\\(\\)", "b\\[same\\[item\\]\\]")
  expect_refused(M({ lt ~ random_walk(1, 1, dim = 4); y ~ normal(lt, 1) |> manifest() }), list(y = y), "`lt`", "random_walk", "nuts\\(\\), or variational\\(\\)")
  expect_refused(M({ e ~ ar1(0.5, 1, dim = 4); y ~ normal(e, 1) |> manifest() }), list(y = y), "`e`", "ar1", "nuts\\(\\)")
  expect_refused(M({ st ~ markov(p0, P, dim = 4) |> enumerate(); y ~ normal(mu[st], 1) |> manifest() }),
    list(y = y, p0 = c(0.5, 0.5), P = diag(2), mu = c(0, 1)), "`st`", "markov", "own line for each step")
  expect_refused(M({ R ~ lkj_corr(2, dim = 2); Y ~ multi_normal(m0, sd = m1, corr = R) |> manifest() }),
    list(Y = matrix(y, 2), m0 = c(0, 0), m1 = c(1, 1)), "`R`", "lkj_corr", "inv_wishart")
  expect_refused(M({ m ~ normal(0, 1); y ~ loglik(-(y - m)^2 / 2) |> manifest() }), list(y = y), "`y`", "loglik", "variational\\(\\) or nuts\\(\\)")
  expect_refused(M({ m ~ normal(0, 1); y ~ mixture(normal(m, 1), normal(0, 3), weights = c(0.5, 0.5)) |> manifest() }),
    list(y = y), "mixture", "enumerate")
  expect_refused(M({ k ~ poisson(2, dim = 4); y ~ normal(k, 1) |> manifest() }), list(y = y), "`k`", "poisson", "categorical")
  expect_refused(M({ k ~ binomial(3, 0.5, dim = 4); y ~ normal(k, 1) |> manifest() }), list(y = y), "`k`", "binomial")
  expect_refused(M({ k ~ negative_binomial(3, 0.5, dim = 4); y ~ normal(k, 1) |> manifest() }), list(y = y), "`k`", "negative_binomial")
  expect_refused(M({ m ~ normal(0, 1); y ~ poisson(exp(m)) |> manifest() |> censor(upper = 2) }), list(y = c(0, 1, 2, 2)), "`y`", "censor")
})

test_that("a grid in the model is refused by ecm(), which says where it goes", {
  m <- jaba.graph::jaba_model({
    theta ~ normal(0, 1, dim = 2) |> grid()
    y ~ normal(theta[g], 1) |> manifest()
  })
  expect_error(cond_ecm(cond_model(m, list(y = c(0.3, -0.2, 1.1, 0.4), g = c(1, 2, 1, 2)))), "ecm(integral = grid(61))", fixed = TRUE)
})

test_that("blocks of latent variables with other numbers of units: a testlet, groups of persons, schools", {
  set.seed(1)
  d <- list(y = rnorm(40), person = rep(1:5, 8), ts = rep(1:2, each = 20), ya = rnorm(8), pa = rep(1:4, 2), yb = rnorm(6), pb = rep(1:3, 2), ka = rep(1:2, each = 4),
    kb = rep(1:2, each = 3), zero = c(0, 0), I2 = diag(2))
  testlet <- jaba.graph::jaba_model({
    theta ~ normal(0, 1, dim = 5) |> quadrature()
    g ~ normal(0, 1, dim = c(5, 2)) |> quadrature()
    y ~ normal(theta[person] + g[person, ts], 1) |> manifest()
  })
  groups <- jaba.graph::jaba_model({
    P ~ inv_wishart(4, I2)
    ea ~ multi_normal(zero, cov = P, dim = 4) |> quadrature()
    eb ~ multi_normal(zero, cov = P, dim = 3) |> quadrature()
    ya ~ normal(ea[pa, ka], 1) |> manifest()
    yb ~ normal(eb[pb, kb], 1) |> manifest()
  })
  expect_error(stop_unit_mismatch(cond_model(testlet, d), "theta", 5, "g", 10), "write each column as its own variable", fixed = TRUE)
  expect_error(cond_ecm(cond_model(groups, d)), "Groups of persons: write one latent variable for all persons.*'Two groups'")
  # Schools with a slope, read next to the persons or by the prior of the persons: another model than groups of persons
  d <- c(d, list(sch = rep(1:2, 20), schp = c(1, 2, 1, 2, 1), x = rnorm(40)))
  schools <- \(theta, mean) eval(bquote(jaba.graph::jaba_model({
    P ~ inv_wishart(4, I2)
    u ~ multi_normal(zero, cov = P, dim = 2) |> quadrature()
    theta ~ normal(.(theta), 1, dim = 5) |> quadrature()
    y ~ normal(.(mean), 1) |> manifest()
  })))
  for (m in list(schools(0, quote(theta[person] + u[sch, 1] + u[sch, 2] * x)), schools(quote(u[schp, 1] + u[schp, 2]), quote(theta[person])))) {
    expect_error(cond_ecm(cond_model(m, d)), "`u` has 2 and `theta` has 5. The model connects them.*use gibbs\\(\\), nuts\\(\\) or variational\\(\\)$")
  }
})

test_that("a bound that depends on an unknown: exact in Gibbs, refused for ECM", {
  m <- jaba.graph::jaba_model({
    b1 ~ normal(0, 1)
    b2 ~ normal(0, 1, lower = b1)
    y ~ normal(b1 + b2, 1) |> manifest()
  })
  y <- c(0.5, -0.4, 0.3, 0.1)
  cm <- cond_model(m, list(y = y))
  expect_error(cond_ecm(cm), "`b2`.*unknown")
  g <- seq(-5, 5, 0.02)
  w <- outer(g, g, \(a, b) dnorm(a) * ifelse(b > a, dnorm(b) / pnorm(a, lower.tail = FALSE), 0) * exp(-2 * (a + b - mean(y))^2))
  ref <- c(sum(w * g), sum(t(w) * g)) / sum(w)
  set.seed(1)
  s <- summary(cond_gibbs(cm, n_iter = 8000, n_burn = 500))
  expect_lt(max(abs(s$estimate - ref) / (s$sd / sqrt(s$ess_bulk))), 4)
})

test_that("data truncated at an unknown bound: the normalizing constant is in the density, ECM is refused", {
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    x ~ normal(a, 1) |> manifest()
    y ~ normal(0, 1, lower = a) |> manifest()
  })
  y <- c(0.5, 1, 2, 0.7)
  x <- c(-0.4, 0.2)
  cm <- cond_model(m, list(y = y, x = x))
  expect_error(cond_ecm(cm), "`y` depends on an unknown")
  f <- \(a) dnorm(a, log = TRUE) + sum(dnorm(x, a, 1, log = TRUE)) + sum(dnorm(y, log = TRUE) - pnorm(a, lower.tail = FALSE, log.p = TRUE))
  v <- cm$values
  v$a[] <- -0.3
  expect_equal(full_logjoint(cm, v), f(-0.3), tolerance = 1e-10)
  g <- seq(-5, 0.5, 0.001)
  w <- exp(vapply(g, f, numeric(1)))
  set.seed(1)
  s <- summary(cond_gibbs(cm, n_iter = 5000, n_burn = 500))
  expect_lt(abs(s$estimate - sum(w * g) / sum(w)) / (s$sd / sqrt(s$ess_bulk)), 4)
})

test_that("the table and the densities agree", {
  s <- cond_support()
  expect_setequal(names(s), c("name", "gibbs_observed", "ecm_observed", "gibbs_unknown", "ecm_unknown", "note"))
  words <- support_table()
  yes <- words$ir[words$observed == "yes" | words$unknown == "yes"]
  here <- c(names(dist_table), names(jaba.graph::registered_distributions()), "dcat", "ddirch", "dmnorm", mat_dists, ordinal_dists)
  expect_true(all(yes %in% here))
  # Every distribution of the model language is in the table
  expect_equal(setdiff(names(getFromNamespace("dsl_dists", "jaba.graph")), s$name), character())
  expect_true(all(nzchar(s$note[s$gibbs_observed == "no" | s$gibbs_unknown == "no"])))
})

test_that("the help page shows the table of the code", {
  rd <- test_path("../../man/graph_methods.Rd")
  skip_if_not(file.exists(rd), "man/ is not here")
  # roxygen writes `x` as \\code{x}
  plain <- function(x) trimws(gsub("\\\\code\\{([^}]*)\\}", "`\\1`", x))
  text <- plain(readLines(rd))
  # Distributions that other test files registered are not in the help page
  own <- sub("^d_", "", names(jaba.graph::registered_distributions()))
  for (what in c("distributions", "modifiers")) {
    lost <- setdiff(plain(unlist(strsplit(support_rd(what), "\n"))), text)
    expect_equal(lost[!gsub("`", "", sub(" .*", "", lost)) %in% own], character())
  }
})

test_that("cond_ecm() refuses what only cond_gibbs() can compute", {
  m <- jaba.graph::jaba_model({
    m ~ normal(0, 2)
    b ~ normal(0, 1)
    x ~ normal(m, 1) |> manifest()
    y ~ normal(b * x, 1) |> manifest()
  })
  cm <- cond_model(m, list(x = c(NA, 0.2, 1, -0.4), y = c(1, 0.4, 0.7, 0)))
  expect_error(check_engine(cm, "ecm"), "`x` has missing values.*gibbs")
  # cond_ecm() itself must call check_engine() (one line in R/ecm.R)
  expect_error(cond_ecm(cm), "`x` has missing values.*gibbs")
})

test_that("a response above the number of categories stops", {
  d <- list(y = c(1, 3, 2, 5, 1), k = c(0, 1, 2, 3), id = c(1, 2, 3, 4, 4))
  expect_refused(jaba.graph::jaba_model({
    g ~ normal(0, 1)
    y ~ categorical(logit = g * k) |> manifest()
  }), d, "y has values above 4, the number of categories")
  expect_refused(jaba.graph::jaba_model({
    w ~ dirichlet(c(1, 1, 1))
    y ~ categorical(w) |> manifest()
  }), d, "above 3, the number of categories")
  expect_refused(jaba.graph::jaba_model({
    k ~ normal(0, 1, dim = 3) |> ordered()
    u ~ normal(0, 1, dim = 4)
    y ~ ordered_logistic(u[id], k) |> manifest()
  }), d[c("y", "id")], "above 4, the number of categories")
  expect_refused(jaba.graph::jaba_model({
    st ~ normal(0, 1, dim = 2)
    u ~ normal(0, 1, dim = 4)
    y ~ partial_credit(eta = u[id], steps = st) |> manifest()
  }), d[c("y", "id")], "above 3, the number of categories")
})

test_that("variational() is refused by cond_ecm(), with the package that has it", {
  set.seed(1)
  d <- list(g = rep(1:10, each = 5), G = 10)
  d$y <- rnorm(10)[d$g] + rnorm(50)
  m <- jaba.graph::jaba_model({
    mu ~ normal(0, 5)
    u ~ normal(0, 1, dim = G) |> variational()
    y ~ normal(mu + u[g], 1) |> manifest()
  })
  cm <- cond_model(m, d)
  expect_error(cond_ecm(cm), "`u` is marked variational().*jaba.torch")
  expect_equal(dim(cond_gibbs(cm, n_iter = 5, n_burn = 5)$draws), c(5L, 11L))
})
