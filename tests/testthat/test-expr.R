# Evaluation of expressions in C++ (R/expr.R): agrees with evaluation in R, and expressions that vectorization would get
# wrong must be done row by row

entries <- function(cm) unlist(lapply(ls(cm$prog), \(k) cm$prog[[k]]), recursive = FALSE)

test_that("compiled expressions equal the R evaluation at new values", {
  models <- list(
    list(model_2pl, sim_2pl()), list(model_probit_ln, sim_2pl()), list(model_rt, sim_2pl()),
    list(model_grm, sim_poly(N = 50, J = 4, type = "grm")), list(model_tppcm, sim_poly(N = 50, J = 4, type = "tppcm")),
    list(model_nrm, sim_poly(N = 50, J = 4, type = "tppcm"))
  )
  set.seed(1)
  for (m in models) {
    cm <- cond_model(m[[1]], m[[2]])
    plain <- cm
    plain$prog <- NULL
    for (i in 1:3) {
      v <- sorted_jitter(cm)
      for (k in seq_along(cm$ir$decls)) {
        if (cm$ir$decls[[k]]$type == "stoch") expect_equal(decl_loglik(cm, k, v), decl_loglik(plain, k, v), tolerance = 1e-12)
      }
    }
    expect_true("vm" %in% vapply(entries(cm), `[[`, "", "kind"))
  }
})

test_that("Gibbs draws are the same with and without compiled expressions", {
  for (m in list(list(model_2pl, sim_2pl()), list(model_grm, sim_poly(N = 60, J = 3, type = "grm")))) {
    cm <- cond_model(m[[1]], m[[2]])
    plain <- cm
    plain$prog <- NULL
    set.seed(4)
    a <- cond_gibbs(cm, n_iter = 20, n_burn = 220)$draws
    set.seed(4)
    b <- cond_gibbs(plain, n_iter = 20, n_burn = 220)$draws
    expect_equal(a, b, tolerance = 1e-8)
  }
})

test_that("matrix products and inprod() are taken row by row", {
  # The whole matrix used to be summed into one number, and every row got the same (wrong) mean
  set.seed(2)
  N <- 9
  d <- list(X = matrix(rnorm(3 * N), N), y = rnorm(N), row = seq_len(N))
  b <- c(0.5, -1, 2)
  ref <- dnorm(d$y, c(d$X %*% b), 1, log = TRUE)
  forms <- list(
    jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = 3)
      y ~ normal(X %*% b, 1, observed = TRUE)
    }),
    jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = 3)
      y ~ normal(inprod(X[row, ], b[1:3]), 1, observed = TRUE)
    }),
    jaba.graph::jaba_model({
      b ~ normal(0, 1, dim = 3)
      y ~ normal(sum(X[row, ] * b[1:3]), 1, observed = TRUE)
    })
  )
  for (m in forms) {
    cm <- cond_model(m, d[names(d) %in% all.names(m$expr)])
    v <- cm$values
    v$b[] <- b
    k <- length(cm$ir$decls)
    expect_equal(decl_loglik(cm, k, v), ref)
    # The fused loops must use the same row by row sum
    expect_equal(loglik_by(cm, k, v, rep_len(1:2, N), 2), as.vector(rowsum(ref, rep_len(1:2, N))))
    # b is a normal vector drawn as a whole
    expect_lt(max(cond_check_conditionals(cm)), 1e-7)
  }
})

test_that("a regression written as X %*% b samples the closed-form posterior", {
  skip_if_not_installed("coda")
  set.seed(3)
  N <- 80
  X <- cbind(1, rnorm(N), rnorm(N))
  y <- c(X %*% c(0.5, -1, 0.8)) + rnorm(N)
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = 3)
    y ~ normal(X %*% b, 1, observed = TRUE)
  })
  g <- cond_gibbs(cond_model(m, list(X = X, y = y)), n_iter = 5000, n_burn = 500)
  V <- solve(crossprod(X) + diag(3) / 4)
  se <- sqrt(diag(V)) / sqrt(coda::effectiveSize(g$draws))
  expect_lt(max(abs((colMeans(g$draws) - c(V %*% crossprod(X, y))) / se)), z_max)
  expect_close(apply(g$draws, 2, sd) / sqrt(diag(V)), rep(1, 3), 0.1)
})

test_that("an expression that vectorizes wrongly falls back to row-by-row evaluation", {
  # sort() evaluated on the whole column would mix all rows
  cm <- cond_model(model_2pl, sim_2pl())
  k <- length(cm$ir$decls)
  expr <- quote(sort(c(a[item[i]], theta[person[i]]))[2])
  v <- sorted_jitter(cm)
  d <- cm$ir$decls[[k]]
  item <- cm$input_env$item %||% cm$values$item
  person <- cm$input_env$person %||% cm$values$person
  expect_equal(eval_decl(cm, k, expr, v), pmax(v$a[item], v$theta[person]))
  kinds <- vapply(cm$prog[[as.character(k)]], `[[`, "", "kind")
  expect_true("rows" %in% kinds)
  # max() and sum() with several arguments are rewritten as row-wise pmax() and addition, with no need for evaluation row by
  # row
  n_rows <- sum(kinds == "rows")
  expect_equal(eval_decl(cm, k, quote(max(a[item[i]], theta[person[i]])), v), pmax(v$a[item], v$theta[person]))
  expect_equal(eval_decl(cm, k, quote(sum(a[item[i]], theta[person[i]], 1)), v), v$a[item] + v$theta[person] + 1)
  kinds <- vapply(cm$prog[[as.character(k)]], `[[`, "", "kind")
  expect_equal(sum(kinds == "rows"), n_rows)
})

test_that("the categorical and ordinal kernels match the R formulas", {
  set.seed(5)
  z <- matrix(rnorm(40, 0, 3), 10)
  x <- c(sample(4, 8, TRUE), 5, NA)
  lp <- z - log(rowSums(exp(z)))
  expect_equal(.cat_loglik(z, as.numeric(x)), c(lp[cbind(1:8, x[1:8])], -Inf, -Inf))
  expect_equal(.cat_loglik(matrix(c(0, 800), 1), 1), -800)
  eta <- rnorm(10)
  cut <- t(apply(matrix(rnorm(30), 10), 1, sort))
  disc <- matrix(runif(30, 0.5, 2), 10)
  y <- as.numeric(sample(4, 10, TRUE))
  for (dist in c("dtppcm", "dordlogit", "dordprobit")) {
    ref <- ordinal_logp_r(dist, eta, cut, if (dist == "dtppcm") disc else 1)[cbind(1:10, y)]
    expect_equal(.ordinal_loglik(ordinal_type(dist), eta, cut, if (dist == "dtppcm") disc else matrix(1), y), ref)
  }
})

test_that("fused sums equal decl_loglik() summed by group, whatever the number of threads", {
  set.seed(6)
  models <- list(
    list(model_2pl, sim_2pl(N = 900, J = 5)), list(model_probit_ln, sim_2pl(N = 900, J = 5)),
    list(model_rt, sim_2pl(N = 900, J = 5)), list(model_grm, sim_poly(N = 900, J = 4, type = "grm")),
    list(model_pcm, sim_poly(N = 900, J = 4)), list(model_nrm, sim_poly(N = 900, J = 4, type = "tppcm"))
  )
  for (m in models) {
    cm <- cond_model(m[[1]], m[[2]])
    v <- sorted_jitter(cm)
    for (k in which(vapply(cm$ir$decls, \(d) d$n_rows > 100, NA))) {
      group <- rep_len(c(1:7, NA), cm$ir$decls[[k]]$n_rows)
      ref <- sum_by(decl_loglik(cm, k, v), as.integer(group), 7)
      out <- lapply(c(1, 4), \(t) with_threads(t, loglik_by(cm, k, v, group, 7)))
      expect_equal(out[[1]], ref, tolerance = 1e-12)
      expect_identical(out[[1]], out[[2]])
    }
  }
})
