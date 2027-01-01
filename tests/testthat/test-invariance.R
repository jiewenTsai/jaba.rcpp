# Group moves: that the likelihood does not change is seen from the expression; when it cannot be seen, the move is not
# made (R/invariance.R)

inv_model <- function(e) {
  prior <- list(k = quote(k ~ normal(0, 1)), a = quote(a ~ lognormal(0, 0.5, dim = J)), b = quote(b ~ normal(0, 1, dim = J)),
    theta = quote(theta ~ normal(0, 1, dim = N)))
  body <- as.call(c(as.name("{"), unname(prior[names(prior) %in% all.vars(e)]), bquote(y ~ bernoulli(logit = .(e), observed = TRUE))))
  eval(bquote(jaba.graph::jaba_model(.(body))))
}
inv_data <- function(N = 12, J = 3, seed = 1) {
  set.seed(seed)
  list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N), y = rbinom(N * J, 1, 0.5))
}
inv_moves <- function(e) {
  cm <- cond_model(inv_model(e), inv_data())
  set.seed(1)
  moves <- jaba.rcpp:::group_moves(cm, cond_plan(cm))
  names(moves) <- vapply(moves, `[[`, "", "type")
  list(cm = cm, moves = moves)
}

test_that("the proof holds for the usual forms and fails when the likelihood can change", {
  shift <- list(type = "shift", t = "theta", coef = list(b = 1))
  scale <- list(type = "scale", t = "theta", coef = list(a = -1, b = 1))
  proves <- function(e, move) {
    cm <- cond_model(inv_model(e), inv_data())
    jaba.rcpp:::decl_invariant(cm, move, length(cm$ir$decls))
  }
  for (e in expression(theta[person] - b[item] + k, a[item] * (theta[person] - b[item]) + k, a[item] * theta[person] - a[item] * b[item] + 1.7 * k,
    pmax(theta[person] - b[item], k), k * (theta[person] - b[item])^2, exp(-(b[item] - theta[person])) / (1 + exp(theta[person] - b[item])) + k)) {
    expect_true(proves(e, shift), label = deparse1(e))
  }
  for (e in expression(a[item] * (theta[person] - b[item]) + k, k + a[item]^2 * theta[person] * b[item], theta[person] / b[item] + k, log(a[item] * b[item]) + k)) {
    expect_true(proves(e, scale), label = deparse1(e))
  }
  # Terms that cannot be seen near the starting values
  for (e in expression(theta[person] - b[item] + pmax(k - 5, 0) * theta[person], theta[person] - b[item] + 1e-9 * k * theta[person],
    theta[person] - b[item] * (1 + k), pmax(theta[person], k) - b[item], theta[person] - pmin(b[item], 40) + k)) {
    expect_false(proves(e, shift), label = deparse1(e))
  }
  for (e in expression(a[item] * theta[person] - b[item] + k, a[item] * (theta[person] - b[item]) + k * theta[person])) {
    expect_false(proves(e, scale), label = deparse1(e))
  }
})

test_that("a multiplier is matched to the element that it moves", {
  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    cc ~ normal(0, 1.5, dim = c(J, 2)) |> ordered(axis = 2)
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
  })
  d <- inv_data()
  d$y <- rep(1:3, 12)
  cm <- cond_model(m, d)
  move <- list(type = "shift", t = "theta", coef = list(cc = list(var = "a", sign = 1)))
  expect_true(jaba.rcpp:::decl_invariant(cm, move, length(cm$ir$decls)))
  move$coef$cc$sign <- -1
  expect_false(jaba.rcpp:::decl_invariant(cm, move, length(cm$ir$decls)))
  move$coef$cc <- 1
  expect_false(jaba.rcpp:::decl_invariant(cm, move, length(cm$ir$decls)))
})

test_that("a move that cannot be shown to keep the likelihood is not made", {
  # A shift does not change the likelihood when k is less than 2, but it does when k is greater
  expect_null(inv_moves(quote(theta[person] - b[item] + pmax(k - 2, 0) * theta[person]))$moves$shift)
  r <- inv_moves(quote(theta[person] - b[item] + k))
  expect_true(r$moves$shift$quadratic)
  set.seed(1)
  expect_lt(max(cond_check_mixing(r$cm)), 1e-7)
})
