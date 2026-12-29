# rt_model() 與 rt_priors()：和 birtRcpp 的內建模型相同（fixtures），以及寫法上的檢查

# birt_data() 換成 cond_data() 的名稱：時間有自己的索引
rt_data <- function(w) {
  s <- birt_ref("data")[[w]]
  suppressWarnings(cond_data(s$Y, log_time = s$lt, cov = if (!is.null(s$x)) cbind(x = s$x)))
}
rt_names <- c(lam = "lambda", s2 = "sigma2", b1 = "beta_theta_x", b2 = "beta_zeta_x")
rt_values <- function(ref) {
  v <- ref$values[lengths(ref$values) > 0]
  names(v) <- ifelse(names(v) %in% names(rt_names), rt_names[names(v)], names(v))
  # 1PL 的 a 是常數 1，新的模型裡沒有這個參數
  if (all(v$a == 1)) v$a <- NULL
  v
}
rt_ref_model <- function(key, ...) {
  k <- strsplit(key, "_")[[1]]
  rt_model(k[1], k[2], speed_var = if (k[3] == "fixed") "fixed" else "free", cov = if (k[1] %in% c("irt", "latreg", "latent")) "x", ...)
}

expect_birt_fit <- function(key, prior, priors = rt_priors()) {
  ref <- birt_ref("ecm")[[key]]
  fit <- cond_ecm(cond_model(rt_ref_model(key, priors = priors), rt_data(sub("_.*", "", key))), prior = prior)
  want <- rt_values(ref)
  expect_true(all(names(want) %in% names(fit$values)), info = key)
  for (v in names(want)) expect_lt(max(abs(as.numeric(fit$values[[v]]) - want[[v]])), 1e-3, label = paste(key, v))
  expect_lt(abs(as.numeric(logLik(fit)) - ref$logLik), if (prior == "ml") 1e-4 else 1e-2, label = paste(key, "logLik"))
  expect_equal(attr(logLik(fit), "df"), ref$npar, info = key)
}

test_that("ability models, and one joint model, give the fits of birtRcpp", {
  for (key in c("irt_1pl_free", "irt_2pl_free", "null_2pl_free")) expect_birt_fit(key, "ml")
  # 結構參數平坦的先驗，和 birtRcpp 的 map 是同一個模型
  for (key in c("irt_1pl_map", "irt_2pl_map")) expect_birt_fit(key, "map", rt_priors(beta = "flat", speed = "flat"))
})

test_that("all joint models give the fits of birtRcpp: 1PL and 2PL, free and fixed speed variance, ml and map", {
  skip_on_cran()
  keys <- setdiff(names(birt_ref("ecm")), c("long", "sim_2pl", "irt_1pl_free", "irt_2pl_free", "null_2pl_free", "irt_1pl_map", "irt_2pl_map"))
  expect_length(keys, 21)
  for (key in keys) {
    if (endsWith(key, "_map")) expect_birt_fit(key, "map", rt_priors(beta = "flat", speed = "flat")) else expect_birt_fit(key, "ml")
  }
})

test_that("the printed model, read again, is the same model", {
  d <- rt_data("latreg")
  m <- rt_model("latreg", cov = "x", priors = rt_priors(b = c(0, 1, -4, 4), sigma = c(shape = 2, scale = 1)))
  text <- utils::capture.output(print(m))
  body <- text[startsWith(text, "  ")]
  again <- eval(parse(text = c("jaba.graph::jaba_model({", body, "})")))
  expect_equal(deparse(again$expr), deparse(m$expr))
  expect_equal(cond_ecm(cond_model(again, d))$values, cond_ecm(cond_model(m, d))$values)
})

test_that("derived quantities are formulas in the parameters", {
  m <- rt_model("null")
  v <- list(cc = 0.3, v = 0.4)
  expect_equal(eval(attr(m, "derived")$var_speed, v), 0.49)
  expect_equal(eval(attr(m, "derived")$cor_ability_speed, v), 0.3 / 0.7)
  expect_named(attr(rt_model("null", speed_var = "fixed"), "derived"), "cor_ability_speed")
})

test_that("quantile models and several covariates", {
  text <- deparse1(rt_model("cross", quantile = 0.25)$expr)
  expect_match(text, "lt ~ asymmetric_laplace(lambda[item_t] - zeta[person_t] - rho[item_t] * theta[person_t], sigma[item_t], 0.25", fixed = TRUE)
  text <- deparse1(rt_model("latent", quantile = "q", cov = c("x1", "x2"), intercept = TRUE)$expr)
  expect_match(text, "asymmetric_laplace(beta_zeta_0 + beta_zeta_x1 * x1 + beta_zeta_x2 * x2 + cc * theta, v, q, dim = N)", fixed = TRUE)
  # Gibbs：和 birtRcpp 的長鏈相同（25% 分位數，速度變異數可動）
  skip_on_cran()
  ref <- birt_ref("gibbs")$posterior$cross_0.25
  d <- rt_data("cross")
  set.seed(3)
  g <- cond_gibbs(cond_model(rt_model("cross", quantile = 0.25), d), n_iter = 6000, n_burn = 1000, monitor = c("lambda", "sigma", "v"))
  s <- summary(g)
  name <- sub("item0*", "", sub("^sigma\\[", "s2[", sub("^lambda\\[", "lam[", s$par)))
  r <- ref[match(name, ref$par), ]
  z <- (s$mean - r$mean) / sqrt(s$sd^2 / pmax(s$ess, 10) + r$sd^2 / r$ess)
  expect_lt(max(abs(z)), 4.5)
})

test_that("intercepts: only the priors identify them, and the model runs", {
  s <- birt_ref("data")$latreg
  expect_warning(d <- cond_data(s$Y, log_time = s$lt, cov = cbind(x = s$x + 5)), "not centred")
  fit <- cond_ecm(cond_model(rt_model("latreg", cov = "x", intercept = TRUE), d))
  expect_true(all(c("beta_theta_0", "beta_zeta_0") %in% names(coef(fit))))
})

test_that("refusals name the model and what to write", {
  expect_error(rt_model("latreg"), "rt_model(\"null\")", fixed = TRUE)
  expect_error(rt_model("cross", cov = "x"), "no covariates")
  expect_error(rt_model("latent", speed_var = "fixed"), "available for \"null\"")
  expect_error(rt_model("irt", speed_var = "fixed"), "no speed")
  expect_error(rt_model("null", quantile = 0.5), "available for \"cross\"")
  expect_error(rt_model("cross", quantile = 1.2), "between 0 and 1")
  expect_error(rt_model("cross", quantile = c(0.25, 0.5)), "cond_fit_set")
  expect_error(rt_model("irt", cov = rnorm(3)), "names of covariates")
  expect_error(rt_model("irt", cov = "theta"), "`theta` cannot be used")
  expect_error(rt_model("irt", cov = "my age"), "cannot be used")
  expect_error(rt_model("irt", priors = list()), "rt_priors")
})

test_that("rt_priors(): defaults, forms, julia", {
  text <- function(p, v, ...) deparse1(prior_call(p[[v]], ...))
  p <- rt_priors()
  expect_equal(text(p, "a", quote(J)), "normal(1, 1, dim = J, lower = 0)")
  expect_equal(text(p, "sigma", quote(J)), "half_t_var(3, 1, dim = J)")
  expect_equal(text(rt_priors(b = c(sd = 2, mean = 1)), "b"), "normal(1, 2)")
  expect_equal(text(rt_priors(b = c(0, 1, -4, 4)), "b"), "normal(0, 1, lower = -4, upper = 4)")
  expect_equal(text(rt_priors(speed = c(shape = 2, scale = 1)), "speed"), "inv_gamma(2, 1)")
  expect_equal(text(rt_priors(speed = "flat"), "speed"), "half_flat()")
  expect_equal(text(rt_priors(a = "flat"), "a"), "half_flat()")
  expect_equal(text(rt_priors(rho = "flat"), "rho"), "flat()")
  expect_output(print(p), "sigma2 +~ half_t_var\\(3, 1\\)")
  expect_error(rt_priors(a = 1), "rt_priors(a = ) needs c(mean, sd), or \"flat\"", fixed = TRUE)
  expect_error(rt_priors(b = c(0, -1)), "sd must be positive")
  expect_error(rt_priors(b = c(0, 1, 2, 1)), "lower must be below upper")
  expect_error(rt_priors(sigma = c(3, 0)), "must be positive")
  # julia：lambda 以 log 時間的平均與標準差為中心
  j <- rt_priors("julia")
  d <- rt_data("null")
  expect_equal(text(j, "lambda"), "normal(lt_mean, lt_sd, lower = 0)")
  expect_equal(c(d$lt_mean, d$lt_sd), c(mean(d$lt), sd(d$lt)))
  cm <- cond_model(rt_model("null", priors = j), d)
  # 手算的對數先驗與概似
  v <- cond_ecm(cm)$values
  ig <- \(x) dgamma(1 / x, 0.001, 0.001, log = TRUE) - 2 * log(x)
  prior <- sum(dnorm(v$a, 1, 1, log = TRUE) - pnorm(0, 1, 1, FALSE, TRUE)) + sum(dnorm(v$b, log = TRUE) - log(pnorm(4) - pnorm(-4))) +
    sum(dnorm(v$lambda, d$lt_mean, d$lt_sd, log = TRUE) - pnorm(0, d$lt_mean, d$lt_sd, FALSE, TRUE)) + sum(ig(v$sigma2)) + ig(v$v) + dnorm(v$cc, log = TRUE)
  fit <- cond_ecm(cm)
  expect_equal(tail(fit$objective, 1) - as.numeric(logLik(fit)), prior, tolerance = 1e-6)
})
