# 八類核心模型的共用工具，test-eight-1 到 test-eight-8 用 source() 讀。這個檔案沒有測試。
# 對照值都是手寫的：概似、二階微分、後驗的重要性抽樣都不經過 jaba

# 標準常態的梯形法節點：積分的函數是解析的，誤差隨間距指數下降，斜率大時比 Gauss-Hermite 準
eight_rule <- function(step = 0.1, range = 8) {
  x <- seq(-range, range, by = step)
  list(x = x, lw = stats::dnorm(x, log = TRUE) + log(step))
}

eight_row_lse <- function(L) {
  top <- apply(L, 1, max)
  top + log(rowSums(exp(L - top)))
}

eight_long <- function(Y) list(y = c(Y), person = rep(seq_len(nrow(Y)), ncol(Y)), item = rep(seq_len(ncol(Y)), each = nrow(Y)), N = nrow(Y), J = ncol(Y))

# 作答相同的人只算一次
eight_patterns <- function(Y) {
  key <- apply(Y, 1, paste, collapse = " ")
  first <- !duplicated(key)
  list(Y = Y[first, , drop = FALSE], n = as.numeric(table(factor(key, key[first]))))
}

# f 在 x 的一階與二階差分：再走一步牛頓能增加多少（gain）、那一步是幾個標準誤（shift）、觀察資訊的標準誤（se）
eight_check <- function(f, x) {
  p <- length(x)
  f0 <- f(x)
  h <- rep(1e-3, p)
  for (k in 1:2) h <- vapply(seq_len(p), \(i) {
    e <- replace(numeric(p), i, h[i])
    d2 <- -(f(x + e) + f(x - e) - 2 * f0) / h[i]^2
    if (is.finite(d2) && d2 > 0) 0.01 / sqrt(d2) else h[i]
  }, 1)
  at <- \(i, k) replace(numeric(p), i, k * h[i])
  H <- matrix(0, p, p)
  for (i in seq_len(p)) for (j in seq_len(i)) {
    H[i, j] <- H[j, i] <- if (i == j) (f(x + at(i, 1)) + f(x - at(i, 1)) - 2 * f0) / h[i]^2 else
      (f(x + at(i, 1) + at(j, 1)) - f(x + at(i, 1) - at(j, 1)) - f(x - at(i, 1) + at(j, 1)) + f(x - at(i, 1) - at(j, 1))) / (4 * h[i] * h[j])
  }
  g <- vapply(seq_len(p), \(i) (f(x + at(i, 1)) - f(x - at(i, 1))) / (2 * h[i]), 1)
  V <- solve(-H)
  list(gain = sum(g * (V %*% g)) / 2, shift = max(abs(V %*% g) / sqrt(diag(V))), se = sqrt(diag(V)), V = V)
}

eight_climb <- function(f, u) {
  g <- \(p) if (is.finite(v <- f(p))) -v else 1e10
  o <- stats::optim(u, g, method = "BFGS", control = list(maxit = 500, reltol = 1e-12))
  o <- stats::nlminb(o$par, g, control = list(rel.tol = 1e-13, eval.max = 2000, iter.max = 1000))
  list(u = o$par, value = -o$objective)
}

# 執行並收集警告
eight_run <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = \(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(value = v, warnings = w)
}

# 收斂的 ML 擬合：估計值是手寫概似的極大點，對數概似與標準誤和手寫的相同。
# pick 把一個具名清單（values 或 se）排成 f 的參數順序
expect_eight_top <- function(fit, f, pick, label, tol_se = 2e-3) {
  x <- pick(fit$values)
  k <- eight_check(f, x)
  testthat::expect_true(fit$converged, label = paste(label, "converged"))
  testthat::expect_lt(abs(as.numeric(stats::logLik(fit)) - f(x)), 1e-3, label = paste(label, "log-likelihood error"))
  testthat::expect_lt(k$gain, 1e-5, label = paste(label, "gain of one more Newton step"))
  testthat::expect_lt(k$shift, 5e-3, label = paste(label, "that step in standard errors"))
  testthat::expect_lt(max(abs(pick(cond_se(fit)$se) / k$se - 1)), tol_se, label = paste(label, "relative error of the standard errors"))
  invisible(f(x))
}

# 從 n 組亂數起點出發：說收斂而且沒有警告的，都要在同一個最高點（best 是手寫概似的最大值）。至少 n_ok 組要這樣
expect_eight_starts <- function(cm, f, pick, draw, best, label, n = 6, n_ok = n - 1, ...) {
  gap <- vapply(seq_len(n), \(s) {
    set.seed(s)
    init <- utils::modifyList(cm$values, draw(cm$values))
    r <- eight_run(cond_ecm(cm, prior = "ml", init = init, ...))
    if (!r$value$converged || length(r$warnings) > 0) return(NA_real_)
    best - f(pick(r$value$values))
  }, 1)
  testthat::expect_true(all(is.na(gap) | abs(gap) < 1e-4), label = sprintf("%s: starts that converge without a warning reach the maximum (below it by %s)",
    label, paste(signif(gap, 3), collapse = ", ")))
  testthat::expect_gte(sum(!is.na(gap)), n_ok, label = paste(label, "number of starts that converge without a warning"))
}

# 後驗的平均與標準差：眾數上的多變量 t 當提案的重要性抽樣。lp 是不受限的 u 的對數後驗（含變數變換的 Jacobian），
# stat 把 u 換成要比較的量（具名向量）
eight_posterior <- function(lp, u0, stat, n = 15000, df = 5, seed = 99) {
  m <- eight_climb(lp, u0)
  V <- eight_check(lp, m$u)$V
  p <- length(u0)
  set.seed(seed)
  Z <- matrix(stats::rnorm(n * p), n) / sqrt(stats::rchisq(n, df) / df)
  U <- sweep(1.1 * Z %*% chol((V + t(V)) / 2), 2, m$u, `+`)
  l <- apply(U, 1, lp)
  l[!is.finite(l)] <- -Inf
  lw <- l + (df + p) / 2 * log1p(rowSums(Z^2) / df)
  w <- exp(lw - max(lw))
  w <- w / sum(w)
  X <- t(apply(U, 1, stat))
  mean <- colSums(w * X)
  D <- sweep(X, 2, mean)^2
  v <- colSums(w * D)
  list(mean = mean, sd = sqrt(v), mcse = sqrt(colSums(w^2 * D)), mcse2 = sqrt(colSums(w^2 * sweep(D, 2, v)^2)), ess = 1 / sum(w^2))
}

# draws 的欄要有 ref 的名稱。平均與二次動差（對參考平均的離差平方）的差要在蒙地卡羅誤差的 z_max 倍內。
# 抽得很慢時 z 看不出錯，所以平均的蒙地卡羅誤差要小，標準差的比也要在 1 / (1 + ratio) 到 1 + ratio
expect_eight_posterior <- function(draws, ref, label, ratio = 0.3) {
  testthat::expect_gt(ref$ess, 1000, label = paste(label, "effective sample size of the reference"))
  D <- draws[, names(ref$mean), drop = FALSE]
  size <- floor(nrow(D) / 30)
  mcse <- \(X) apply(X, 2, \(x) stats::sd(colMeans(matrix(x[seq_len(30 * size)], size))) / sqrt(30))
  worst <- \(z) sprintf("%s %.2f", names(z)[which.max(abs(z))], z[which.max(abs(z))])
  se <- mcse(D)
  z <- (colMeans(D) - ref$mean) / sqrt(se^2 + ref$mcse^2)
  testthat::expect_lt(max(abs(z)), z_max, label = sprintf("%s: z of the means (%s)", label, worst(z)))
  D2 <- sweep(D, 2, ref$mean)^2
  z2 <- (colMeans(D2) - ref$sd^2) / sqrt(mcse(D2)^2 + ref$mcse2^2)
  testthat::expect_lt(max(abs(z2)), z_max, label = sprintf("%s: z of the variances (%s)", label, worst(z2)))
  testthat::expect_lt(max(se / ref$sd), 0.15, label = paste(label, "Monte Carlo error in posterior SDs"))
  r <- log(apply(D, 2, stats::sd) / ref$sd)
  testthat::expect_lt(max(abs(r)), log(1 + ratio), label = sprintf("%s: log ratio of the SDs (%s)", label, worst(r)))
}
