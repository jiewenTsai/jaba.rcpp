# 對照用的數值：birtRcpp 0.3.0 在模擬資料上的結果，存成 tests/testthat/fixtures/birt_*.rds。
# birtRcpp 停用後，測試讀這些檔案，不再裝它。執行：Rscript data-raw/birt_fixtures.R（在套件資料夾裡，約五分鐘）。
# 讀法與模型寫法在 tests/testthat/helper-birt.R。
#
# 參數名稱照 jaba 的寫法：a、b、lam（log 時間的截距）、s2（log 時間的變異數，分位數模型是 ALD 的尺度）、
# b1（能力對 x 的迴歸）、b2（速度對 x）、cc（速度對能力）、v（速度的殘差變異數）、rho（時間對能力，cross 模型）。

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

# ---- 資料 ----------------------------------------------------------------------
plain <- function(s) {
  true <- unclass(attr(s, "true_para"))
  list(Y = matrix(as.integer(s$Y), nrow(s$Y)), lt = if (!is.null(s$log_t)) unname(as.matrix(s$log_t)),
    x = if (!is.null(s$X)) as.numeric(s$X), true = true[!vapply(true, is.null, TRUE)])
}
save(lapply(sims, plain), "data")

# ---- ECM ----------------------------------------------------------------------
# birtRcpp 的參數換成 jaba 的名稱
# 速度變異數固定時沒有 v（latent 模型不能固定）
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
# 很多題：41 個節點不夠，用 161 個。資料由 helper-birt.R 的 birt_long() 重做
long <- quiet(ecm(make("null", 500, 100), model = "null", control = ecm_control(nodes = 161, tol = 1e-10)))
ecm_out$long <- record(long, "null")
# test-ecm.R 的 2PL：sim_2pl(N = 300, J = 5, seed = 5)
source("tests/testthat/helper-models.R")
d5 <- sim_2pl(N = 300, J = 5, seed = 5)
ecm_out$sim_2pl <- record(ecm(input_data(matrix(d5$y, d5$N, d5$J)), model = "irt", control = ecm_control(nodes = 41, tol = 1e-12)), "irt")
save(ecm_out, "ecm")

# ---- 分位數模型的 ECM -------------------------------------------------------------
# max_score 是工作概似在解上的最大梯度：離 0 遠的擬合沒有收斂到底，converged 不夠
qr <- list()
for (w in c("latent", "cross")) for (q in c(0.25, 0.5, 0.75, 0.9)) for (s in list(c("2pl", "free"), c("2pl", "fixed"), c("1pl", "free"))) {
  if (w == "latent" && s[2] == "fixed") next
  f <- quiet(ecm(sims[[w]], model = w, quantile = q, itemtype = s[1], speed_var = s[2], control = ecm_control(tol = 1e-11, max_iter = 3000)))
  qr[[paste(w, s[1], s[2], q, sep = "_")]] <- c(record(f, w), quantile = q)
}
save(qr, "quantile")

# ---- 分數、檢定 -------------------------------------------------------------------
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

# 多一項的 LM 檢定：第 2 題有 DIF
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
# 同一份資料（null）上的 null 與 cross
on_null <- quiet(ecm(sims$null, model = "cross", control = ecm_control(tol = 1e-12, max_iter = 5000)))
tests$anova <- list(cross_on_null = record(on_null, "cross"), table = as.data.frame(unclass(anova(free$null, on_null))))
tests$preknowledge <- lapply(free[c("null", "latent")], \(f) as.data.frame(preknowledge_test(f, compromised = 1:2)))
tests$recovery <- lapply(free, \(f) {
  p <- c("a", "b", if (!is.null(f$ecm$par$lambda)) c("lambda", "sigma2t"), "ability")
  do.call(rbind, lapply(p, \(v) as.data.frame(compare_para(f, v))))
})
save(tests, "tests")

# ---- Gibbs --------------------------------------------------------------------
# 抽樣值的欄換成 jaba 的名稱（cor、var_speed 換成 cc、v）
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
  # 每人的邊際對數概似乘上 1e5 存成整數：irt 存全部 200 次，其他存前 40 次
  keep <- if (w == "irt") seq_len(nrow(M)) else 1:40
  gibbs_out$marginal[[w]] <- list(draws = signif(draws_of(M, w), 8), loglik_1e5 = matrix(as.integer(round(ll[keep, ] * 1e5)), length(keep)),
    deviance = -2 * rowSums(ll), indices = as.data.frame(fit_indices(f)))
}
# 長的鏈：後驗平均、標準差、有效樣本數，先驗是 rtirt_priors()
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

# ---- 變分貝氏 -------------------------------------------------------------------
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
