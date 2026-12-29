# 參數不變性的分數檢定：和 birtRcpp 存下來的統計量比，並看該停的有沒有停

skip_if_not_installed("strucchange")

birt_null_fit <- function(w) {
  cm <- cond_model(birt_model(w), birt_data(w))
  init <- cm$values
  v <- birt_values(birt_ref("ecm")[[paste0(w, "_2pl_free")]], cm)
  init[names(v)] <- v
  cond_ecm(cm, prior = "ml", n_nodes = c(theta = 21, zeta = 3), tol = 1e-10, init = init)
}

test_that("all 32 score tests of birtRcpp are reproduced", {
  ref <- birt_ref("tests")
  for (w in c("null", "cross")) {
    fit <- birt_null_fit(w)
    d <- birt_data(w)
    time <- as.numeric(rowsum(d$lt, d$person))
    group <- factor(rep(1:2, 100))
    for (parm in c("accuracy", "rt")) for (test in c("DM", "CvM", "maxLM", "LM")) for (how in c("block", "full")) {
      r <- suppressMessages(cond_score_test(fit, if (test == "LM") group else time,
        pars = if (parm == "accuracy") c("a", "b") else c("lam", "s2", if (w == "cross") "rho"),
        by = if (how == "block") "item", test = test, decorrelate = how))
      key <- paste(w, parm, test, how, sep = "_")
      s <- ref$score[[key]]
      expect_equal(r$n, s$n, label = key)
      expect_lt(max(abs(r$statistic - s$statistic)), 1e-3, label = key)
      expect_lt(max(abs(r$p.value - s$p.value)), 1e-3, label = key)
      expect_equal(r$p.holm, as.numeric(s$p.holm), tolerance = 1e-3, label = key)
    }
    if (w == "null") {
      z <- ref$cluster$z
      r <- cond_score_test(fit, z, pars = c("a", "b"), cluster = ref$cluster$cluster)
      expect_equal(r$statistic, ref$cluster$result$statistic, tolerance = 1e-4)
      expect_equal(r$p.value, ref$cluster$result$p.value, tolerance = 1e-4)
      expect_equal(attr(r, "clusters"), 100)
      # 由時間算的調節變數和速度有關，但作答的參數不讀速度
      expect_no_message(cond_score_test(fit, time, pars = c("a", "b")))
    }
  }
})

dif_data <- function(N = 300, J = 5, dif = 0, impact = 0, seed = 1) {
  set.seed(seed)
  z <- rep(0:1, length.out = N)
  theta <- rnorm(N) + impact * z
  d <- list(N = N, J = J, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), z = z)
  eta <- theta[d$person] - seq(-1, 1, length.out = J)[d$item] + dif * (d$item == 2) * z[d$person]
  d$y <- rbinom(N * J, 1, plogis(eta))
  d
}

rasch <- jaba.graph::jaba_model({
  b ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

test_that("the item with DIF is found, and the groups of `by` carry the labels", {
  d <- dif_data(dif = 1.2)
  d$item <- factor(paste0("q", d$item))
  fit <- cond_ecm(cond_model(rasch, d[names(d) != "z"]), prior = "ml")
  r <- cond_score_test(fit, d$z == 1, by = "item")
  expect_s3_class(r, "jaba_cond_test")
  expect_named(r, c("parameters", "n", "statistic", "p.value", "p.holm"))
  expect_equal(r$parameters, c("all", paste0("q", 1:5)))
  expect_equal(attr(r, "test"), "LM")
  expect_equal(which.min(r$p.holm), 3)
  expect_lt(r$p.holm[3], 0.01)
  expect_equal(r$p.holm[-1], p.adjust(r$p.value[-1], "holm"))
  expect_output(print(r), "Score test of parameter invariance \\(LM\\): moderator a factor with 2 levels")
  # LM 手算：兩組分數和的二次式
  S <- estfun.jaba_cond_ecm(fit)
  s <- colSums(S[d$z == 1, ])
  expect_equal(r$statistic[1], drop(s %*% solve(crossprod(S), s)) / 0.25, tolerance = 1e-4)
  one <- cond_score_test(fit, d$z == 1, pars = "b[q2]")
  expect_equal(one$statistic, r$statistic[3], tolerance = 1e-10)
  expect_equal(cond_score_test(fit, d$z == 1, pars = 2)$statistic, one$statistic)
  expect_error(cond_score_test(fit, d$z, pars = "d"), "no parameter is called `d`")
  expect_error(cond_score_test(fit, d$z, by = "items"), "Did you mean `item`")
})

test_that("a moderator that is related to ability gives a message, until it is in the mean", {
  d <- dif_data(impact = 1)
  fit <- cond_ecm(cond_model(rasch, d[names(d) != "z"]), prior = "ml")
  expect_message(cond_score_test(fit, d$z, pars = "b"), "related to `theta`.*theta ~ normal\\(g \\* z")
  with_mean <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1)
    theta ~ normal(g * z, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  fit2 <- cond_ecm(cond_model(with_mean, d), prior = "ml")
  expect_no_message(cond_score_test(fit2, d$z, pars = "b"))
  expect_no_message(cond_score_test(fit2, factor(d$z, labels = c("m", "f")), pars = "b"))
})

test_that("moderators that cannot be tested stop with the reason", {
  d <- dif_data(N = 100)
  fit <- cond_ecm(cond_model(rasch, d[names(d) != "z"]), prior = "ml")
  set.seed(1)
  z <- rnorm(100)
  expect_error(cond_score_test(fit), "one value per person")
  expect_error(cond_score_test(fit, z[1:10]), "10 values, and the fit has 100 persons")
  expect_error(cond_score_test(fit, replace(z, 7, NA)), "missing for 1 of the persons \\(the first is 7\\)")
  expect_error(cond_score_test(fit, rep(1, 100)), "same value for everybody")
  expect_error(cond_score_test(fit, z, test = "LM"), "must be a factor")
  expect_error(cond_score_test(fit, factor(rep(1:4, 25)), test = "DM"), "unordered factor")
  expect_error(cond_score_test(fit, z, cluster = rep(1:10, 10)), "constant within clusters")
  expect_error(cond_score_test(fit, z, cluster = 1:3), "one label for each of the 100 persons")
  expect_error(cond_score_test(fit, rep(1:4, 25), cluster = rep(1:4, 25)), "cannot be tested with 4 clusters")
  expect_error(cond_score_test(cond_ecm(fit$cm), z), "posterior mode")
})

test_that("a named moderator follows the labels of the persons", {
  d <- dif_data(N = 100)
  id <- sprintf("p%03d", 100:1)
  d$person <- factor(id[d$person])
  fit <- cond_ecm(cond_model(rasch, d[names(d) != "z"]), prior = "ml")
  set.seed(3)
  z <- setNames(rnorm(100), id)
  a <- cond_score_test(fit, z)
  expect_equal(cond_score_test(fit, z[sample(100)])$statistic, a$statistic)
  # 標籤排成 p001、p002……
  expect_equal(cond_score_test(fit, unname(z[sort(id)]))$statistic, a$statistic)
  names(z)[1] <- "someone"
  expect_error(cond_score_test(fit, z), "not the labels of `theta`")
})

test_that("the size of the tests is right (1000 data sets without DIF)", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  p <- vapply(1:1000, \(i) {
    d <- dif_data(N = 250, seed = 1000 + i)
    fit <- cond_ecm(cond_model(rasch, d[names(d) != "z"]), prior = "ml")
    set.seed(i)
    c(DM = suppressMessages(cond_score_test(fit, rnorm(250)))$p.value,
      LM = suppressMessages(cond_score_test(fit, factor(d$z)))$p.value,
      add = cond_lm_test(fit, add = y ~ delta[item] * z[person], data = list(z = d$z))$p.value[1])
  }, numeric(3))
  rate <- rowMeans(p < 0.05)
  expect_true(all(rate[c("LM", "add")] > 0.03 & rate[c("LM", "add")] < 0.07), info = paste(rate, collapse = " "))
  # DM 用漸近分配，小樣本偏保守
  expect_lt(rate[["DM"]], 0.07)
})

# ---- 同分 ---------------------------------------------------------------------

test_that("with ties the order of the persons makes no difference", {
  skip_if_not_installed("strucchange")
  set.seed(21)
  S <- matrix(rnorm(900), 300, dimnames = list(NULL, c("a", "b", "c")))
  S <- sweep(S, 2, colMeans(S))
  z <- sample(1:6, 300, TRUE)
  for (test in c("DM", "CvM", "maxLM")) {
    x <- score_process_test(S, 1:3, z, test, "block")
    for (i in 1:3) {
      o <- sample(300)
      expect_equal(score_process_test(S[o, ], 1:3, z[o], test, "block"), x)
    }
  }
  # 手算：去相關後每個值結束處的累加
  V <- crossprod(S) / 300
  e <- eigen(V)
  root <- e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)
  B <- apply(rowsum(S, z), 2, cumsum)[1:5, ] %*% root / sqrt(300)
  size <- as.numeric(table(z))
  at <- cumsum(size)[1:5] / 300
  expect_equal(score_process_test(S, 1:3, z, "DM", "block")[["statistic"]], max(abs(B)))
  expect_equal(score_process_test(S, 1:3, z, "CvM", "block")[["statistic"]], sum(size[1:5] / 300 * rowSums(B^2)))
  expect_equal(score_process_test(S, 1:3, z, "maxLM", "block")[["statistic"]], max(rowSums(B^2) / (at * (1 - at))))
  # 只有兩個值時 maxLM 就是兩組的 LM
  two <- ordered(z > 3)
  expect_equal(score_process_test(S, 1:3, two, "maxLM", "block"), score_process_test(S, 1:3, factor(z > 3), "LM", "block"))
  expect_error(score_process_test(S, 1:3, ordered(seq_len(300) < 10), "maxLM", "block"), "needs a cut point")
})

test_that("the p-values at tied points are those of a simulated Brownian bridge", {
  set.seed(22)
  at <- c(0.15, 0.2, 0.6, 0.9)
  R <- 40000
  bridge <- replicate(2, {
    W <- matrix(rnorm(R * 5), R) * rep(sqrt(diff(c(0, at, 1))), each = R)
    for (k in 2:5) W[, k] <- W[, k] + W[, k - 1]
    W[, 1:4] - W[, 5] %o% at
  })
  squares <- bridge[, , 1]^2 + bridge[, , 2]^2
  w <- diff(c(0, at))
  V <- (outer(at, at, pmin) - at %o% at) * sqrt(w %o% w)
  for (q in c(0.5, 0.05)) {
    error <- 5 * sqrt(q * (1 - q) / R)
    dm <- quantile(apply(abs(bridge), 1, max), 1 - q)
    expect_lt(abs(1 - (1 - bridge_max_p(dm, at))^2 - q), error)
    expect_lt(abs(lm_max_p(quantile(apply(squares / rep(at * (1 - at), each = R), 1, max), 1 - q), at, 2) - q), error)
    expect_lt(abs(weighted_chisq_p(quantile(drop(squares %*% w), 1 - q), eigen(V)$values, 2) - q), error)
  }
})
