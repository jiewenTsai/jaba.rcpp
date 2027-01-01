# Reference values: results of birtRcpp 0.3.0 on simulated data, saved as tests/testthat/fixtures/birt_*.rds.
# Now that birtRcpp is retired, the tests read these files and no longer install it.
# Run: Rscript data-raw/birt_fixtures.R (in the package folder, about five minutes).
# How to read them and how the models are written: tests/testthat/helper-birt.R.
#
# Parameter names follow jaba: a, b, lam (intercept of log time), s2 (variance of log time; the scale of the ALD in the
# quantile models), b1 (regression of ability on x), b2 (speed on x), cc (speed on ability), v (residual variance of
# speed), rho (time on ability, cross model).

suppressPackageStartupMessages(library(birtRcpp))
stopifnot(packageVersion("birtRcpp") == "0.3.0")
options(birtRcpp.deprecation = "quiet")
B <- asNamespace("birtRcpp")
out <- "tests/testthat/fixtures"
save <- function(x, name) saveRDS(x, file.path(out, paste0("birt_", name, ".rds")), compress = "xz", version = 3)
quiet <- function(e) suppressWarnings(suppressMessages(e))

models <- c("irt", "null", "latreg", "latent", "cross")
make <- function(w, n = 200, k = 6, seed = 11, p = 1) {
  w <- if (w == "irt") "mlirt" else w
  set.seed(seed)
  cond <- set_cond(n_subj = n, n_item = k, n_feat = p)
  sim_data(cond, sim_para(cond, w), w)
}
sims <- sapply(models, make, simplify = FALSE)

# ---- Data ----------------------------------------------------------------------
plain <- function(s) {
  true <- unclass(attr(s, "true_para"))
  list(Y = matrix(as.integer(s$Y), nrow(s$Y)), lt = if (!is.null(s$log_t)) unname(as.matrix(s$log_t)),
    x = if (!is.null(s$X)) as.numeric(s$X), true = true[!vapply(true, is.null, TRUE)])
}
save(lapply(sims, plain), "data")

# ---- ECM ----------------------------------------------------------------------
# From the parameters of birtRcpp to the names of jaba
# There is no v when the speed variance is fixed (the latent model cannot fix it)
values_of <- function(p, w, fixed = FALSE) {
  g <- function(...) for (n in c(...)) if (length(p[[n]]) > 0) return(as.numeric(p[[n]]))
  x <- switch(w,
    irt = list(a = g("a"), b = g("b"), b1 = g("beta")),
    null = list(a = g("a"), b = g("b"), lam = g("lambda"), s2 = g("sigma2t"), cc = g("c"), v = g("v")),
    latreg = list(a = g("a"), b = g("b"), lam = g("lambda"), s2 = g("sigma2t"), b1 = g("beta1"), b2 = g("beta2"), cc = g("c"), v = g("v")),
    latent = list(a = g("a"), b = g("b"), lam = g("lambda"), s2 = g("sigma2t"), b2 = g("beta"), cc = g("gamma"), v = g("s")),
    cross = list(a = g("a"), b = g("b"), lam = g("lambda"), s2 = g("sigma2t"), rho = g("rho"), v = g("s")))
  if (fixed) x$v <- NULL
  x
}
record <- function(f, w, person = FALSE) {
  e <- f$ecm
  tab <- as.data.frame(e$estimates)
  s <- if (isTRUE(e$map)) NA_real_ else if (isTRUE(f$qr)) {
    E <- B$em_setup(f, e$nodes, FALSE)
    E$q <- f$q
    max(abs(B$em_qr_score(e$x, E)))
  } else max(abs(colSums(B$estfun.rtirt(f))))
  c(list(values = values_of(e$par, w, identical(f$settings$speed_var, "fixed")), estimates = data.frame(parameter = tab$parameter, est = tab$est, se = tab$se),
    logLik = as.numeric(e$logLik), npar = e$npar, nobs = e$nobs, AIC = e$AIC, BIC = e$BIC, converged = e$converged, max_score = s),
    if (person) list(eap = cbind(theta = e$person$theta$mean, zeta = e$person$zeta$mean),
      psd = cbind(theta = e$person$theta$sd, zeta = e$person$zeta$sd), reliability = unclass(reliability(f))))
}
fits <- ecm_out <- list()
for (w in models) for (type in c("2pl", "1pl")) for (sv in if (w %in% c("irt", "latent")) "free" else c("free", "fixed")) {
  key <- paste(w, type, sv, sep = "_")
  fits[[key]] <- quiet(ecm(sims[[w]], model = w, itemtype = type, speed_var = sv, control = ecm_control(tol = 1e-12, max_iter = 5000)))
  ecm_out[[key]] <- record(fits[[key]], w, person = sv == "free")
}
for (w in models) for (type in c("2pl", "1pl")) {
  key <- paste(w, type, "map", sep = "_")
  fits[[key]] <- quiet(ecm(sims[[w]], model = w, itemtype = type, prior = "map", control = ecm_control(tol = 1e-12, max_iter = 5000)))
  ecm_out[[key]] <- record(fits[[key]], w)
}
# Many items: 41 nodes are not enough, use 161. The data are made again by birt_long() in helper-birt.R
long <- quiet(ecm(make("null", 500, 100), model = "null", control = ecm_control(nodes = 161, tol = 1e-10)))
ecm_out$long <- record(long, "null")
# The 2PL of test-ecm.R: sim_2pl(N = 300, J = 5, seed = 5)
source("tests/testthat/helper-models.R")
d5 <- sim_2pl(N = 300, J = 5, seed = 5)
ecm_out$sim_2pl <- record(ecm(input_data(matrix(d5$y, d5$N, d5$J)), model = "irt", control = ecm_control(nodes = 41, tol = 1e-12)), "irt")
save(ecm_out, "ecm")

# ---- ECM of the quantile models ---------------------------------------------------
# max_score is the largest gradient of the working likelihood at the solution: a fit far from 0 has not converged all
# the way, and converged is not enough
qr <- list()
for (w in c("latent", "cross")) for (q in c(0.25, 0.5, 0.75, 0.9)) for (s in list(c("2pl", "free"), c("2pl", "fixed"), c("1pl", "free"))) {
  if (w == "latent" && s[2] == "fixed") next
  f <- quiet(ecm(sims[[w]], model = w, quantile = q, itemtype = s[1], speed_var = s[2], control = ecm_control(tol = 1e-11, max_iter = 3000)))
  qr[[paste(w, s[1], s[2], q, sep = "_")]] <- c(record(f, w), quantile = q)
}
save(qr, "quantile")

# ---- Scores, tests ----------------------------------------------------------------
tests <- list()
free <- sapply(models, \(w) fits[[paste0(w, "_2pl_free")]], simplify = FALSE)
tests$estfun <- lapply(free, \(f) round(unname(B$estfun.rtirt(f)), 6))
tests$bread <- lapply(free, \(f) signif(unname(B$bread.rtirt(f)), 9))
tests$sandwich_se <- lapply(free, \(f) sqrt(diag(sandwich::sandwich(f))))
tests$parameters <- lapply(free, \(f) colnames(B$estfun.rtirt(f)))
z <- rowSums(sims$null$log_t)
g <- factor(rep(1:2, 100))
one <- function(f, m, ...) {
  x <- quiet(score_test(f, m, ...))
  data.frame(parameters = x$parameters, n = x$n, statistic = x$statistic, p.value = x$p.value, p.holm = x$p.holm %||% NA)
}
tests$score <- list()
for (w in c("null", "cross")) for (parm in c("accuracy", "rt")) for (test in c("DM", "CvM", "maxLM", "LM")) for (how in c("block", "full")) {
  zw <- if (test == "LM") g else rowSums(sims[[w]]$log_t)
  tests$score[[paste(w, parm, test, how, sep = "_")]] <- one(free[[w]], zw, parm = parm, test = test, decorrelate = how, by_item = how == "block")
}
set.seed(1)
tests$cluster <- list(cluster = rep(1:100, each = 2), z = rep(rnorm(100), each = 2))
tests$cluster$result <- one(free$null, tests$cluster$z, cluster = tests$cluster$cluster)

# LM test of one more term: item 2 has DIF
set.seed(2)
N <- 600
K <- 6
z <- rbinom(N, 1, 0.5)
th <- rnorm(N)
eta <- outer(th, rep(1, K)) - matrix(seq(-1, 1, length.out = K), N, K, byrow = TRUE)
eta[, 2] <- eta[, 2] + 0.6 * z
Y <- matrix(rbinom(N * K, 1, plogis(eta)), N)
m0 <- block_model(Y = Y, z = z, theta[person] ~ normal(0, 1), a[item] ~ normal(1, 1, lower = 0), b[item] ~ normal(0, 3),
  Y ~ bernoulli_logit(a * (theta - b)))
m1 <- block_model(Y = Y, z = z, theta[person] ~ normal(g * z, 1), g ~ normal(0, 1), a[item] ~ normal(1, 1, lower = 0),
  b[item] ~ normal(0, 3), Y ~ bernoulli_logit(a * (theta - b)))
lm_of <- function(m) {
  f <- quiet(ecm(m, prior = "ml", se = FALSE))
  list(logLik = f$loglik, test = as.data.frame(unclass(quiet(score_test(f, add = Y ~ delta[item] * z)))))
}
tests$lm <- list(Y = matrix(as.integer(Y), N), z = as.integer(z), dif = lm_of(m0), dif_impact = lm_of(m1))
tests$independence <- lapply(free[-1], \(f) {
  x <- quiet(ci_test(f))
  list(items = data.frame(item = x$item, delta = x$delta, statistic = x$statistic, p.value = x$p.value), overall = attr(x, "overall"))
})
# null and cross on the same data (null)
on_null <- quiet(ecm(sims$null, model = "cross", control = ecm_control(tol = 1e-12, max_iter = 5000)))
tests$anova <- list(cross_on_null = record(on_null, "cross"), table = as.data.frame(unclass(anova(free$null, on_null))))
tests$preknowledge <- lapply(free[c("null", "latent")], \(f) as.data.frame(preknowledge_test(f, compromised = 1:2)))
tests$recovery <- lapply(free, \(f) {
  p <- c("a", "b", if (!is.null(f$ecm$par$lambda)) c("lambda", "sigma2t"), "ability")
  do.call(rbind, lapply(p, \(v) as.data.frame(compare_para(f, v))))
})
save(tests, "tests")

# ---- Gibbs --------------------------------------------------------------------
# The columns of the draws get the names of jaba (cor, var_speed become cc, v)
draws_of <- function(M, w) {
  names <- colnames(M)
  names <- sub("item0*", "", names)
  names <- sub("^lambda\\[", "lam[", names)
  names <- sub("^sigma2t\\[", "s2[", names)
  names <- sub("^beta_ability\\[x1\\]$", "b1", sub("^beta_speed\\[x1\\]$", "b2", names))
  names <- sub("^beta\\[x1\\]$", if (w == "irt") "b1" else "b2", sub("^b_ability$", "cc", names))
  names <- sub("^var_speed$", "v", names)
  colnames(M) <- names
  if ("cor_ability_speed" %in% names) {
    sd <- sqrt(M[, "v"])
    r <- M[, "cor_ability_speed"]
    M[, "v"] <- M[, "v"] * (1 - r^2)
    M[, "cor_ability_speed"] <- r * sd
    colnames(M)[names == "cor_ability_speed"] <- "cc"
  }
  M
}
gibbs_out <- list(marginal = list(), posterior = list())
for (w in models) {
  f <- quiet(gibbs(sims[[w]], model = w, n_iter = 600, n_chain = 2, seed = 1, control = gibbs_control(verbose = FALSE)))
  M <- signif(B$post_draws(f, 200), 6)
  xn <- colnames(f$post$settings$X)
  ll <- t(vapply(seq_len(nrow(M)), \(i) B$marg_ll_draw(f, B$draw_pars(M[i, ], f$data$items, xn)), numeric(200)))
  # The marginal log-likelihood of each person times 1e5, saved as an integer: irt saves all 200 draws, the others the
  # first 40
  keep <- if (w == "irt") seq_len(nrow(M)) else 1:40
  gibbs_out$marginal[[w]] <- list(draws = signif(draws_of(M, w), 8), loglik_1e5 = matrix(as.integer(round(ll[keep, ] * 1e5)), length(keep)),
    deviance = -2 * rowSums(ll), indices = as.data.frame(fit_indices(f)))
}
# Long chains: posterior means, standard deviations, effective sample sizes; the priors are rtirt_priors()
runs <- c(lapply(models, \(w) list(w, list())), list(list("irt", list(itemtype = "1pl")), list("null", list(itemtype = "1pl")),
  list("null", list(speed_var = "fixed")), list("cross", list(speed_var = "fixed")), list("latent", list(quantile = 0.25)),
  list("cross", list(quantile = 0.25))))
for (r in runs) {
  slow <- r[[1]] == "latent" && length(r[[2]]) > 0
  f <- quiet(do.call(gibbs, c(list(sims[[r[[1]]]], model = r[[1]], n_iter = if (slow) 150000 else 20000, n_chain = 2, seed = 1,
    control = gibbs_control(verbose = FALSE, fit_indices = FALSE)), r[[2]])))
  D <- lapply(B$post_mcmc(f), \(m) draws_of(as.matrix(m), r[[1]]))
  all <- do.call(rbind, D)
  moving <- apply(all, 2, stats::sd) > 0
  D <- lapply(D, \(m) m[, moving])
  all <- all[, moving]
  ess <- Reduce(`+`, lapply(D, coda::effectiveSize))
  key <- paste(c(r[[1]], unlist(r[[2]])), collapse = "_")
  gibbs_out$posterior[[key]] <- data.frame(par = colnames(all), mean = colMeans(all), sd = apply(all, 2, sd), ess = ess, row.names = NULL)
  if (key == "null") gibbs_out$person_fit <- as.data.frame(person_fit(f))
}
save(gibbs_out, "gibbs")

# ---- Variational Bayes ------------------------------------------------------------
vi_of <- function(m, ...) {
  v <- vi(m, ...)
  list(elbo = utils::tail(v$elbo, 1), iterations = v$iterations, converged = v$converged, summary = data.frame(v$summary, row.names = NULL))
}
s <- make("irt", 300, 5, 8, 2)
Y <- unname(s$Y)
m <- block_model(Y = Y, theta[person] ~ normal(0, 1), a[item] ~ normal(1, 1, lower = 0), b[item] ~ normal(0, 3),
  Y ~ bernoulli_logit(a * (theta - b)))
vb <- list(irt = c(list(Y = matrix(as.integer(Y), 300)), vi_of(m, list(step_gibbs(theta, a, b), step_shift(theta = 1, b = 1)))))
s <- make("cross", 200, 5, 8)
Y <- unname(s$Y)
LT <- unname(s$log_t)
m <- block_model(Y = Y, logT = LT, theta[person] ~ normal(0, 1), zeta[person] ~ normal(0, sqrt(v)), v ~ half_t(3, 1),
  a[item] ~ normal(1, 1, lower = 0), b[item] ~ normal(0, 3), lambda[item] ~ normal(0, 10), rho[item] ~ normal(0, 1),
  sigma2[item] ~ half_t(3, 1), Y ~ bernoulli_logit(a * (theta - b)), logT ~ normal(lambda - zeta - rho * theta, sqrt(sigma2)))
init <- list(lambda = colMeans(LT))
e <- quiet(ecm(m, init = init))
vb$cross <- c(list(Y = matrix(as.integer(Y), 200), lt = LT), vi_of(m, init = init),
  list(ecm = data.frame(parameter = e$estimates$parameter, est = e$estimates$est)))
save(vb, "vi")

print(file.size(list.files(out, "^birt_", full.names = TRUE)))
