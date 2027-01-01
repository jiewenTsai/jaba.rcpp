# Values of birtRcpp (helper-birt.R): the jaba models and the saved values say the same thing

test_that("the built-in models reach the log-likelihood and the estimates of birtRcpp (ML)", {
  ref <- birt_ref("ecm")
  for (k in list(c("irt", "2pl", "free"), c("null", "2pl", "free"), c("latent", "2pl", "free"), c("cross", "2pl", "free"),
    c("latreg", "1pl", "fixed"))) {
    w <- k[1]
    type <- k[2]
    speed <- k[3]
    r <- ref[[paste(k, collapse = "_")]]
    cm <- cond_model(birt_model(w, type, speed), birt_data(w))
    n <- if (w == "irt") 41 else c(theta = 21, zeta = 3)
    fit <- cond_ecm(cm, prior = "ml", n_nodes = n, tol = 1e-8)
    label <- paste(w, type, speed)
    expect_lt(abs(as.numeric(logLik(fit)) - r$logLik), 1e-4, label = label)
    expect_equal(attr(logLik(fit), "df"), r$npar, label = label)
    v <- birt_values(r, cm)
    expect_setequal(names(v), setdiff(cm$est_vars, c("theta", "zeta")))
    expect_lt(max(abs(unlist(fit$values[names(v)]) - unlist(v))), 1e-3, label = label)
  }
})

test_that("every stored model gives the fit of birtRcpp with the default nodes: 1PL and 2PL, free and fixed speed variance, ml and map", {
  skip_on_cran()
  ref <- birt_ref("ecm")
  keys <- setdiff(names(ref), c("long", "sim_2pl"))
  expect_length(keys, 26)
  for (key in keys) {
    k <- strsplit(key, "_")[[1]]
    map <- k[3] == "map"
    cm <- cond_model(birt_model(k[1], k[2], if (k[3] == "fixed") "fixed" else "free", flat = map), birt_data(k[1]))
    fit <- cond_ecm(cm, prior = if (map) "map" else "ml")
    v <- birt_values(ref[[key]], cm)
    expect_lt(max(abs(unlist(fit$values[names(v)]) - unlist(v))), 1e-3, label = key)
    expect_lt(abs(as.numeric(logLik(fit)) - ref[[key]]$logLik), if (map) 1e-2 else 1e-4, label = key)
    expect_equal(attr(logLik(fit), "df"), ref[[key]]$npar, info = key)
  }
})

test_that("with the priors of the items, the posterior mode is that of birtRcpp", {
  ref <- birt_ref("ecm")
  for (w in c("irt", "null")) {
    r <- ref[[paste0(w, "_2pl_map")]]
    cm <- cond_model(birt_model(w, flat = TRUE), birt_data(w))
    fit <- cond_ecm(cm, n_nodes = if (w == "irt") 41 else c(theta = 21, zeta = 3), tol = 1e-8)
    v <- birt_values(r, cm)
    expect_lt(max(abs(unlist(fit$values[names(v)]) - unlist(v))), 1e-3, label = w)
    expect_lt(abs(as.numeric(logLik(fit)) - r$logLik), 1e-3, label = w)
  }
})

test_that("the posterior draws of birtRcpp give the same marginal log-likelihood per person", {
  ref <- birt_ref("gibbs")$marginal
  for (w in c("irt", "null", "latreg", "latent", "cross")) {
    cm <- cond_model(birt_model(w), birt_data(w))
    fit <- cond_ecm(cm, prior = "ml", n_nodes = if (w == "irt") 41 else c(theta = 21, zeta = 3), max_iter = 1) |> suppressWarnings()
    r <- ref[[w]]
    expect_equal(dim(r$draws)[1], 200)
    values <- values_from_draw(cm, r$draws, 7)
    ll <- unit_loglik_at(cm, place_nodes(cm, fit$setup, values), values)
    expect_lt(max(abs(ll - r$loglik_1e5[7, ] / 1e5)), 1e-4, label = w)
  }
})

test_that("the generator of the long test gives the data of birtRcpp", {
  d <- birt_long(200, 6)
  s <- birt_ref("data")$null
  expect_equal(d$y, as.vector(s$Y))
  expect_equal(d$lt, as.vector(s$lt), tolerance = 1e-12)
})

test_that("the fixtures are small", {
  files <- list.files(test_path("fixtures"), "^birt_", full.names = TRUE)
  expect_length(files, 6)
  expect_lt(sum(file.size(files)), 1e6)
})
