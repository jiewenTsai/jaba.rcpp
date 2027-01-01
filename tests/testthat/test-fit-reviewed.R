# Cases found by an independent review (2026-12-28): each one against an answer computed by hand

quiet <- function(e) suppressWarnings(suppressMessages(e))
set.seed(1)
N <- 80
J <- 6
long <- c(as.list(expand.grid(person = 1:N, item = 1:J)), list(N = N, J = J))
th <- rnorm(N)
long$y <- rbinom(N * J, 1, plogis(th[long$person] - seq(-1, 1, length.out = J)[long$item]))
long$t <- rnorm(N * J, 4 - .3 * th[long$person] - 1.2 * long$y, .4)
rasch <- jaba.graph::jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
base <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(rasch, long) |> jaba.graph::integrate_out(theta), ecm("ml")))

# Weights point by point: E(f(theta) | the responses of this person)
nodes <- seq(-7, 7, length.out = 401)
by_hand <- function(b, d, f, persons = seq_len(d$N)) {
  vapply(persons, \(i) {
    r <- which(d$person == i & !is.na(d$y))
    lp <- dnorm(nodes, log = TRUE)
    for (k in r) lp <- lp + plogis((2 * d$y[k] - 1) * (nodes - b[d$item[k]]), log.p = TRUE)
    w <- exp(lp - max(lp))
    sum(w * f(nodes)) / sum(w)
  }, 1)
}

test_that("an outcome that reads another outcome is predicted given its observed value", {
  m <- jaba.graph::jaba_model({
    l ~ normal(0, 5, dim = J)
    dy ~ normal(0, 5)
    s ~ half_normal(1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    t ~ normal(l[item] + ifelse(y == 1, dy, 0), s, observed = TRUE)
  })
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, long) |> jaba.graph::integrate_out(theta), ecm()))
  v <- f$values
  p <- predict(f)
  expect_equal(p$t, as.vector(v$l[long$item] + v$dy * (long$y == 1)), tolerance = 1e-8)
  expect_equal(p$y[1:N], by_hand(v$b, long, \(x) plogis(x - v$b[1])), tolerance = 1e-5)
  new <- list(person = c(1, 1), item = c(2, 2), y = c(0, 1))
  expect_equal(diff(predict(f, new)$t), as.numeric(v$dy), tolerance = 1e-8)
  expect_error(predict(f, new[1:2]), "`newdata` needs the values of `y`", fixed = TRUE)
})

test_that("laplace() gives no scores, no person fit and no reliability", {
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(rasch, long) |> jaba.graph::integrate_out(theta), ecm(integral = jaba.graph::laplace())))
  for (g in list(predict, jaba.graph::reliability, \(f) jaba.graph::person_fit(f, seed = 1))) expect_error(quiet(g(f)), "laplace\\(\\) gives only a mode")
})

test_that("person_fit() reads the person of every row from the model", {
  m <- \(p1, p2) eval(bquote(jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    l ~ normal(0, 5, dim = J)
    r ~ normal(0, 1)
    s ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[.(p1)] - b[item], observed = TRUE)
    t ~ normal(l[.(as.name(paste0("i", p2)))] - r * theta[.(p2)], s, observed = TRUE)
  })))
  o <- withr::with_seed(2, sample(N * J))
  d <- c(long, list(iperson = long$item, p2 = long$person[o], ip2 = long$item[o]))
  d$t <- 4 - .3 * th[d$person] + withr::with_seed(3, rnorm(N * J, 0, .4))
  two <- d
  two$t <- d$t[o]
  a <- quiet(jaba.graph::person_fit(jaba.graph::fit(jaba.graph::jaba_graph(m(quote(person), quote(person)), d) |> jaba.graph::integrate_out(theta), ecm()), seed = 1, draws = 200))
  b <- quiet(jaba.graph::person_fit(jaba.graph::fit(jaba.graph::jaba_graph(m(quote(person), quote(p2)), two) |> jaba.graph::integrate_out(theta), ecm()), by = "person", seed = 1, draws = 200))
  expect_equal(a$statistic, b$statistic, tolerance = .1)
  expect_gt(cor(a$statistic[a$outcome == "t"], b$statistic[b$outcome == "t"]), .99)
})

test_that("factor columns in newdata are matched by their labels", {
  d <- long
  d$person <- factor(sprintf("p%02d", long$person), levels = sprintf("p%02d", N:1))
  d$item <- factor(letters[long$item])
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(rasch, d) |> jaba.graph::integrate_out(theta), ecm("ml")))
  new <- data.frame(person = c("p07", "p03"), item = c("c", "f"))
  want <- predict(f)[c(which(long$person == 7 & long$item == 3), which(long$person == 3 & long$item == 6))]
  expect_equal(predict(f, new), want, tolerance = 1e-10)
  new$person <- factor(new$person)
  new$item <- factor(new$item)
  expect_equal(predict(f, new), want, tolerance = 1e-10)
  p <- quiet(jaba.graph::person_fit(f, seed = 1, draws = 100))
  expect_setequal(p$person, levels(d$person))
  expect_equal(p$n, rep(J, N))
})

test_that("truncated and censored outcomes", {
  d <- list(N = N, x = rnorm(N), z = withr::with_seed(4, abs(rnorm(N, .5, 1))))
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 5)
    s ~ half_normal(2)
    z ~ normal(a, s, lower = 0, observed = TRUE)
  })
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d), ecm()))
  v <- lapply(f$values, as.numeric)
  mass <- integrate(\(x) dnorm(x, v$a, v$s), 0, Inf, rel.tol = 1e-10)$value
  expect_equal(unique(predict(f)), integrate(\(x) x * dnorm(x, v$a, v$s), 0, Inf, rel.tol = 1e-10)$value / mass, tolerance = 1e-6)
  tobit <- jaba.graph::jaba_model({
    a ~ normal(0, 5)
    s ~ half_normal(2)
    z ~ normal(a, s, observed = TRUE) |> censor(upper = 1)
  })
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(tobit, d), ecm()))
  new <- quiet(simulate(f, 1, seed = 1))[[1]]$z
  expect_equal(max(new), 1)
  expect_equal(mean(new == 1), mean(d$z >= 1), tolerance = .4)
  e <- long
  e$t <- pmin(long$t, 4)
  m <- jaba.graph::jaba_model({
    l ~ normal(0, 5, dim = J)
    s ~ half_normal(1)
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    t ~ normal(l[item] - theta[person], s, observed = TRUE) |> censor(upper = 4)
  })
  p <- quiet(jaba.graph::person_fit(jaba.graph::fit(jaba.graph::jaba_graph(m, e) |> jaba.graph::integrate_out(theta), ecm()), seed = 1, draws = 100))
  expect_true(all(is.na(p$p[p$outcome == "t"])))
  expect_match(p$note[p$outcome == "t"][1], "without censoring")
  expect_false(anyNA(p$p[p$outcome == "y"]))
})

test_that("a missing value does not keep a variable from being drawn again", {
  d <- list(N = N, x = rnorm(N))
  d$w <- .5 * d$x + rnorm(N)
  d$z <- .6 * d$w + rnorm(N)
  d$w[3] <- NA
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    b ~ normal(0, 1)
    w ~ normal(a * x, 1, observed = TRUE)
    z ~ normal(b * w, 1, observed = TRUE)
  })
  expect_error(quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d), ecm())), "`w` has missing values and another variable reads it", fixed = TRUE)
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d), gibbs(draws = 100, warmup = 100, chains = 1)))
  new <- quiet(simulate(f, 1, seed = 1))[[1]]
  expect_identical(which(is.na(new$w)), 3L)
  expect_lt(cor(new$w[-3], d$w[-3]), .8)
})

test_that("persons without answers are not counted", {
  d <- long
  d$N <- 3L * N
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(rasch, d) |> jaba.graph::integrate_out(theta), ecm("ml")))
  expect_equal(nobs(f), N)
  expect_equal(quiet(BIC(f)), quiet(BIC(base)), tolerance = 1e-6)
  expect_equal(quiet(jaba.graph::reliability(f)), quiet(jaba.graph::reliability(base)), tolerance = 1e-5)
  d <- long
  d$y[d$person > 50] <- NA
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(rasch, d) |> jaba.graph::integrate_out(theta), ecm("ml")))
  expect_equal(nobs(f), 50)
  s <- predict(f, type = "theta")[1:50, ]
  expect_equal(unname(quiet(jaba.graph::reliability(f))), var(s$mean) / (var(s$mean) + mean(s$sd^2)))
})

test_that("two columns that index the same variable are the same unit", {
  d <- c(long, list(p2 = long$person))
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    l ~ normal(0, 5, dim = J)
    s ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    z ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    t ~ normal(l[item] - .3 * theta[p2] + z[p2], s, observed = TRUE)
  })
  expect_error(quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d) |> jaba.graph::integrate_out(theta), ecm())), "does not say how to treat `z`", fixed = TRUE)
})

test_that("results that were stopped by mistake", {
  own <- function(g, ...) jaba.graph::fit(g, ecm(...))
  g <- jaba.graph::jaba_graph(rasch, long)
  expect_equal(quiet(coef(own(jaba.graph::integrate_out(g, theta), objective = "ml"))), coef(base))
  # Integers and decimals are the same data
  d <- long
  d$y <- as.numeric(d$y)
  expect_equal(diff(quiet(AIC(base, jaba.graph::fit(jaba.graph::jaba_graph(rasch, d) |> jaba.graph::integrate_out(theta), ecm("ml"))))$AIC), 0)
  # Draws with integrate_out(): theta is drawn too, so everything of a gibbs() fit works
  f <- quiet(jaba.graph::fit(jaba.graph::integrate_out(g, theta), gibbs(draws = 400, warmup = 200, chains = 1)))
  s <- predict(f, type = "theta")
  expect_equal(s$mean, predict(quiet(jaba.graph::fit(jaba.graph::integrate_out(g, theta), ecm())), type = "theta")$mean, tolerance = .1)
  expect_gt(quiet(jaba.graph::reliability(f)), .3)
  expect_equal(mean(predict(f)), mean(long$y), tolerance = .05)
  # A few persons fixed
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    theta ~ normal(0, 1, dim = N) |> fix(known)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  expect_error(quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, c(long, list(known = c(1, rep(NA, N - 1))))) |> jaba.graph::integrate_out(theta), ecm())),
    "Run: fit(g, gibbs())", fixed = TRUE)
})

test_that("results after condition_out() are those of the conditional likelihood", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(first)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  d <- c(long, list(first = c(0, rep(NA, J - 1))))
  f <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d) |> jaba.graph::condition_out(theta), ecm("ml")))
  Y <- matrix(long$y, N)
  all <- as.matrix(expand.grid(rep(list(0:1), J)))
  cond <- function(b) {
    e <- exp(-all %*% b)
    sum(-Y %*% b) - sum(log(tapply(e, rowSums(all), sum)[as.character(rowSums(Y))]))
  }
  b <- as.numeric(f$values$b)
  expect_equal(as.numeric(quiet(logLik(f))), cond(b), tolerance = 1e-8)
  H <- optimHess(b[-1], \(x) -cond(c(0, x)), control = list(ndeps = rep(1e-4, J - 1)))
  expect_equal(unname(quiet(vcov(f))), unname(solve(H)), tolerance = 1e-4)
  expect_equal(quiet(AIC(f)), -2 * cond(b) + 2 * (J - 1), tolerance = 1e-8)
  expect_equal(unname(coef(f)), b[-1])
})
