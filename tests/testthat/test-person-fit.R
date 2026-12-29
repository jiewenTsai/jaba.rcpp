# 反應時間的個人適配

test_that("an ECM fit gives the sum of squared standardized residuals", {
  for (w in c("null", "cross")) {
    d <- birt_data(w)
    fit <- cond_ecm(cond_model(birt_model(w), d), max_iter = 30) |> suppressWarnings()
    v <- fit$values
    s <- cond_scores(fit)
    rho <- v$rho %||% rep(0, d$J)
    z2 <- (d$lt - (v$lam[d$item] - s$zeta[d$person] - rho[d$item] * s$theta[d$person]))^2 / v$s2[d$item]
    x <- cond_person_fit(fit)
    expect_lt(max(abs(x$lt - rowsum(z2, d$person))), 1e-10)
    expect_equal(x$df, rep(6L, 200))
    expect_equal(x$p.value, pchisq(x$lt, 6, lower.tail = FALSE))
  }
})

test_that("draws give the posterior mean of the statistic and the share above the limit", {
  d <- birt_small("null", N = 10, J = 4)
  gone <- c(1, 11, 12)
  d$lt[gone] <- NA
  cm <- suppressMessages(cond_model(birt_model("null"), d))
  set.seed(9)
  fit <- cond_gibbs(cm, n_iter = 40, n_burn = 20)
  at <- setdiff(seq_along(d$lt), gone)
  D <- fit$draws
  S <- t(apply(D, 1, function(p) {
    g <- \(v, i) p[sprintf("%s[%d]", v, i)]
    z2 <- (d$lt[at] - g("lam", d$item[at]) + g("zeta", d$person[at]))^2 / g("s2", d$item[at])
    rowsum(as.vector(z2), d$person[at])
  }))
  df <- as.vector(table(d$person[at]))
  x <- cond_person_fit(fit, flag = 0.5)
  expect_equal(x$df, df)
  expect_equal(x$lt, colMeans(S), tolerance = 1e-12)
  expect_equal(x$p_flag, colMeans(sweep(S, 2, qchisq(0.95, df), ">")))
  expect_equal(x$flagged, x$p_flag >= 0.5)
  expect_equal(attr(x, "share"), mean(x$flagged))
  expect_equal(cond_person_fit(fit, n_draws = 2)$lt, colMeans(S[c(1, 40), ]), tolerance = 1e-12)
})

test_that("the sampler agrees with birtRcpp", {
  r <- birt_ref("gibbs")$person_fit
  set.seed(10)
  fit <- cond_gibbs(cond_model(birt_model("null"), birt_data("null")), n_iter = 6000, n_burn = 1000, monitor = c("lam", "s2", "zeta"))
  x <- cond_person_fit(fit)
  expect_lt(max(abs(x$lt - r$lt)), 0.1)
  expect_lt(max(abs(x$p_flag - r$p_flag)), 0.02)
  expect_equal(x$flagged, r$flagged)
})

test_that("times with their own index, labels and lognormal times", {
  d <- birt_small("null", N = 6)
  names(d)[match(c("person", "item"), names(d))] <- c("person_t", "item_t")
  d$person_t <- factor(letters[d$person_t])
  d$tm <- exp(d$lt)
  m <- jaba.graph::jaba_model({
    lam ~ normal(0, 10, dim = J)
    s2 ~ half_t_var(3, 1, dim = J)
    zeta ~ normal(0, 0.5, dim = N) |> quadrature()
    tm ~ lognormal(lam[item_t] - zeta[person_t], sqrt(s2[item_t]), observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d[c("tm", "person_t", "item_t", "N", "J")]))
  x <- cond_person_fit(fit, "tm")
  expect_equal(x$unit, letters[1:6])
  z <- (d$lt - fit$values$lam[d$item_t] + fit$eap[as.integer(d$person_t)]) / sqrt(fit$values$s2[d$item_t])
  expect_equal(x$lt, as.vector(rowsum(z^2, as.integer(d$person_t))), tolerance = 1e-10)
})

test_that("what it cannot do stops with the names of the user", {
  d <- birt_small("null")
  fit <- suppressWarnings(cond_ecm(cond_model(birt_model("null"), d), max_iter = 2))
  expect_error(cond_person_fit(fit, "lt2"), "Did you mean `lt`")
  expect_error(cond_person_fit(fit, "y"), "normal or lognormal")
  expect_error(cond_person_fit(fit, person = "persn"), "Did you mean `person`")
  expect_error(cond_person_fit(fit, flag = 2), "`flag`")
  q <- cond_model(birt_model("cross", quantile = 0.5), birt_small("cross"))
  expect_error(cond_person_fit(cond_gibbs(q, n_iter = 5, n_burn = 5)), "asymmetric_laplace")
  short <- cond_gibbs(cond_model(birt_model("null"), d), n_iter = 5, n_burn = 5, monitor = c("lam", "s2"))
  expect_error(cond_person_fit(short), "zeta.*monitor")
})
