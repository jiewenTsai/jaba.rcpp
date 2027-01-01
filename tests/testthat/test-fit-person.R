# Person fit: against a version written by hand, rate of false alarms, cases with NA
quiet <- function(e) suppressMessages(suppressWarnings(e))
set.seed(3)
N <- 300
J <- 10
pers <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
b0 <- seq(-1.5, 1.5, length.out = J)
th <- rnorm(N)
pers$y <- rbinom(N * J, 1, plogis(th[pers$person] - b0[pers$item]))
rasch <- jaba.graph::jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
one <- function(m, d, ...) quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d) |> jaba.graph::integrate_out(...), ecm()))

test_that("person_fit() of a Rasch model is the hand-written one", {
  f <- one(rasch, pers, theta)
  expect_message(r <- jaba.graph::person_fit(f, draws = 1000, seed = 1), "Persons: person (300)", fixed = TRUE)
  expect_named(r, c("person", "outcome", "n", "statistic", "p", "note"))
  b <- as.numeric(f$values$b)
  Y <- matrix(pers$y, N)
  grid <- seq(-6, 6, length.out = 301)
  P <- plogis(outer(grid, b, "-"))
  lp <- sweep(Y %*% t(log(P)) + (1 - Y) %*% t(log(1 - P)), 2, dnorm(grid, log = TRUE), "+")
  post <- exp(lp - apply(lp, 1, max))
  stat <- function(y, t) {
    pr <- plogis(outer(t, b, "-"))
    I <- rowSums(pr * (1 - pr))
    l <- qlogis(pr)
    B <- rowSums(pr * (1 - pr) * l)
    (rowSums((y - pr) * l) - B / I * rowSums(y - pr)) / sqrt(rowSums(pr * (1 - pr) * l^2) - B^2 / I)
  }
  set.seed(2)
  R <- 2000
  low <- numeric(N)
  for (k in 1:R) {
    t <- grid[apply(post, 1, \(x) sample.int(301, 1, prob = x))]
    low <- low + (stat(matrix(rbinom(N * J, 1, plogis(outer(t, b, "-"))), N), t) <= stat(Y, t) + 1e-9)
  }
  p <- (1 + low) / (R + 1)
  z <- (p - r$p) / sqrt(p * (1 - p) * (1 / 1000 + 1 / R))
  expect_lt(abs(mean(z)), 0.25)
  expect_lt(sd(z), 1.2)
  expect_lt(max(abs(z)), 5)
  expect_output(print(r), "300 tested")
})

test_that("persons who guess get small p values, and missing answers give NA with the reason", {
  d <- pers
  # The five hardest items all right, the five easiest all wrong
  d$y[d$person <= 10] <- as.integer(d$item[d$person <= 10] > 5)
  d$y[d$person == 11] <- NA
  d$y[d$person == 12 & d$item > 1] <- NA
  r <- suppressMessages(jaba.graph::person_fit(one(rasch, d, theta), draws = 400, seed = 1))
  expect_lt(max(r$p[1:10]), 0.02)
  expect_identical(r$note[11:12], c("no answers", "nothing left to test"))
  expect_identical(r$n[11:12], c(0L, 1L))
  expect_true(all(is.na(r$p[11:12])))
  expect_lt(mean(r$p[-(1:12)] < .05), 0.1)
})

test_that("each outcome is tested apart, also after a sampler", {
  d <- pers
  z <- rnorm(N, 0, .3)
  d$lt <- rnorm(N * J, 4 - z[d$person], .4)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 3, dim = J)
    l ~ normal(4, 3, dim = J)
    s ~ half_normal(1)
    sz ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    z ~ normal(0, sz, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    lt ~ normal(l[item] - z[person], s, observed = TRUE)
  })
  a <- suppressMessages(jaba.graph::person_fit(one(m, d, theta, z), draws = 200, seed = 1))
  expect_identical(a$outcome, rep(c("y", "lt"), each = N))
  g <- quiet(jaba.graph::fit(jaba.graph::jaba_graph(m, d), gibbs(draws = 200, warmup = 200)))
  expect_error(jaba.graph::person_fit(g), "cannot tell which index is the person", fixed = TRUE)
  e <- suppressMessages(jaba.graph::person_fit(g, by = "person", draws = 200, seed = 1))
  expect_gt(cor(a$p, e$p), 0.95)
})

test_that("person_fit() stops for latent classes, and for bad arguments", {
  m <- jaba.graph::jaba_model({
    pi ~ dirichlet(c(1, 1))
    b ~ beta(1, 1, dim = c(J, 2))
    z ~ categorical(pi, dim = N)
    y ~ bernoulli(b[item, z[person]], observed = TRUE)
  })
  f <- one(m, pers, z)
  expect_error(jaba.graph::person_fit(f), "not available yet for latent classes", fixed = TRUE)
  expect_error(jaba.graph::person_fit(f, draws = 10), "100 or more", fixed = TRUE)
  expect_error(jaba.graph::person_fit(f, by = "nobody"), "must be an index of the model: ", fixed = TRUE)
})
