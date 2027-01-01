# Several probability vectors (p[item, ] ~ dirichlet): both engines must update row by row. Reference values by hand
set.seed(4)
dr_n <- 40L
dr_j <- 5L
dr_cls <- stats::rbinom(dr_n, 1, 0.5)
dr <- list(person = rep(1:dr_n, dr_j), item = rep(1:dr_j, each = dr_n), N = dr_n, J = dr_j,
  a2 = c(4, 2), a3 = c(1.5, 2, 3), g = rep(1:2, dr_n / 2))
dr$y <- 1L + stats::rbinom(dr_n * dr_j, 2, ifelse(dr_cls[dr$person] == 1, 0.75, 0.25))
dr$x <- stats::rbinom(dr_n * dr_j, 1, ifelse(dr_cls[dr$person] == 1, 0.75, 0.25))
dr_count <- t(sapply(1:dr_j, \(j) tabulate(dr$y[dr$item == j], 3)))
lse_rows <- function(M) {
  m <- apply(M, 1, max)
  sum(m + log(rowSums(exp(M - m))))
}

test_that("each row of p[item, ] has its own Dirichlet conditional and mode", {
  cm <- cond_model(jaba.graph::jaba_model({
    p ~ dirichlet(a3, dim = J)
    y ~ categorical(p[item, ], observed = TRUE)
  }), dr)
  expect_equal(cond_plan(cm)$p$update, "dirichlet")
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
  a <- sweep(dr_count, 2, dr$a3, "+")
  set.seed(1)
  g <- cond_gibbs(cm, n_iter = 4000)
  expect_equal(unname(colMeans(g$draws)), as.vector(a / rowSums(a)), tolerance = 0.02)
  expect_equal(cond_ecm(cm)$values$p, (a - 1) / rowSums(a - 1))
  ml <- cond_ecm(cm, prior = "ml")
  q <- dr_count / rowSums(dr_count)
  expect_equal(ml$values$p, q)
  expect_equal(as.numeric(logLik(ml)), sum(dr_count * log(q)))
  expect_equal(attr(logLik(ml), "df"), dr_j * 2)
})

test_that("an alpha that differs between rows goes to its own row", {
  d <- c(dr, list(al = matrix(1 + (1:15) / 4, 5), row = 1:5))
  cm <- cond_model(jaba.graph::jaba_model({
    p ~ dirichlet(al[row, ], dim = J)
    y ~ categorical(p[item, ], observed = TRUE)
  }), d)
  a <- dr_count + d$al - 1
  expect_equal(cond_ecm(cm)$values$p, a / rowSums(a))
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
})

test_that("p[item, z[person], ] works in both engines", {
  cm <- cond_model(jaba.graph::jaba_model({
    w ~ dirichlet(a2)
    p ~ dirichlet(a3, dim = c(J, 2))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ categorical(p[item, z[person], ], observed = TRUE)
  }), dr, inits = list(p = aperm(array(c(0.6, 0.3, 0.1, 0.1, 0.3, 0.6), c(3, 2, dr_j)), c(3, 2, 1))))
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
  for (prior in c("map", "ml")) {
    fit <- cond_ecm(cm, prior = prior, tol = 1e-10)
    Y <- matrix(dr$y, dr_n)
    L <- sapply(1:2, \(k) log(fit$values$w[k]) + rowSums(sapply(1:dr_j, \(j) log(fit$values$p[j, k, ][Y[, j]]))))
    expect_equal(as.numeric(logLik(fit)), lse_rows(L))
    expect_gt(min(diff(fit$objective)), -1e-8)
    expect_lt(cond_check_ecm(fit)$optim_gain, 1e-6)
  }
})

test_that("class weights by group and by another class work in both engines", {
  X <- matrix(dr$x, dr_n)
  ini <- list(p = cbind(rep(0.3, dr_j), rep(0.7, dr_j)))
  item_part <- \(p) sapply(1:2, \(k) X %*% log(p[, k]) + (1 - X) %*% log(1 - p[, k]))
  cm <- cond_model(jaba.graph::jaba_model({
    w ~ dirichlet(a2, dim = 2)
    p ~ beta(2, 2, dim = c(J, 2))
    z ~ categorical(w[g, ], dim = N) |> enumerate()
    x ~ bernoulli(p[item, z[person]], observed = TRUE)
  }), dr, inits = ini)
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
  fit <- cond_ecm(cm, tol = 1e-10)
  v <- fit$values
  expect_equal(as.numeric(logLik(fit)), lse_rows(log(v$w[dr$g, ]) + item_part(v$p)))
  chk <- cond_check_ecm(fit)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$gradient, 1e-3)
  # Each probability vector has its own sum restriction for the standard errors: with two classes the two are equal
  se <- cond_se(fit)$se$w
  expect_equal(se[, 1], se[, 2], tolerance = 1e-6)
  cm <- cond_model(jaba.graph::jaba_model({
    w ~ dirichlet(a2)
    A ~ dirichlet(a2, dim = 2)
    p ~ beta(2, 2, dim = c(J, 2))
    z1 ~ categorical(w, dim = N) |> enumerate()
    z2 ~ categorical(A[z1, ], dim = N) |> enumerate()
    x ~ bernoulli(p[item, z2[person]], observed = TRUE)
  }), dr, inits = ini)
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
  fit <- cond_ecm(cm, tol = 1e-9)
  v <- fit$values
  expect_equal(as.numeric(logLik(fit)), lse_rows(sweep(item_part(v$p), 2, log(drop(v$w %*% v$A)), "+")))
  expect_lt(cond_check_ecm(fit)$optim_gain, 1e-6)
})

test_that("a dirichlet row that is not read as it is stops", {
  m <- jaba.graph::jaba_model({
    p ~ dirichlet(a3, dim = J)
    y ~ categorical(p[item, ] / 2 + 0.1, observed = TRUE)
  })
  expect_error(cond_plan(cond_model(m, dr)), "must be categorical\\(p\\[row, \\]\\). `y` reads it in another way")
})

test_that("the free scale treats every probability vector on its own", {
  b <- list(var = "p", update = "dirichlet", n_elem = 6L, rows = list(c(1, 3, 5), c(2, 4, 6)))
  x <- c(0.2, 0.1, 0.3, 0.6, 0.5, 0.3)
  u <- block_to_free(b, x)
  expect_equal(u, log(c(0.2 / 0.5, 0.3 / 0.5, 0.1 / 0.3, 0.6 / 0.3)))
  expect_equal(block_from_free(b, u), x)
  expect_equal(block_n_free(b), 4L)
  expect_equal(block_free_names(b), c("p[1]", "p[3]", "p[2]", "p[4]"))
})

test_that("the Dirichlet update is used only when categorical() reads the probabilities as they are", {
  fit <- function(e, d = list(z = c(rep(1L, 2), rep(2L, 38)))) {
    m <- eval(bquote(jaba.graph::jaba_model({
      p ~ dirichlet(c(1, 1))
      z ~ categorical(.(e), observed = TRUE)
    })))
    cond_plan(cond_model(m, d))
  }
  # When all probabilities are above 0.2, pmax(p, 0.2) equals p: half of the random seeds used to compute it as p
  for (seed in 1:6) {
    set.seed(seed)
    expect_error(fit(quote(pmax(p, 0.2))), "must be categorical\\(p\\). `z` reads it in another way")
  }
  expect_error(fit(quote(pmax(p, 1e-12))), "in another way")
  expect_error(fit(quote(p^1.0000001)), "in another way")
  expect_s3_class(fit(quote(p)), "jaba_cond_plan")
  expect_s3_class(fit(quote((p))), "jaba_cond_plan")
  # The class decides which position within a row is read
  m <- jaba.graph::jaba_model({
    p ~ dirichlet(c(1, 1))
    k ~ categorical(c(0.5, 0.5), dim = 40)
    z ~ categorical(p[c(k, 1)], observed = TRUE)
  })
  expect_error(cond_plan(cond_model(m, list(z = rep(1:2, 20)))))
})
