# 手上的參數值當成抽樣結果：一列一次抽樣，欄名同 cond_gibbs()
as_draws <- function(cm, draws) structure(list(draws = draws, cm = cm), class = "jaba_cond_gibbs")

draws_of_values <- function(cm, ...) {
  D <- do.call(rbind, lapply(list(...), \(v) unlist(lapply(names(v), \(x) stats::setNames(as.numeric(v[[x]]), jaba.rcpp:::elem_names(x, length(v[[x]]), cm))))))
  as_draws(cm, D)
}

# birtRcpp 五個模型的邊際對數概似，能力與速度都用密的梯形法直接積分（不經過套件）
brute_marginal <- function(w, d, p, step = 0.05, half = 8) {
  xb <- \(b) if (is.null(b)) rep(0, d$N) else b * d$x
  z <- seq(-half, half, by = step)
  vapply(seq_len(d$N), function(j) {
    r <- which(d$person == j)
    i <- d$item[r]
    th <- xb(p$b1)[j] + z
    lp <- stats::dnorm(z, log = TRUE) + rowSums(vapply(seq_along(r), \(m) stats::dbinom(d$y[r[m]], 1,
      stats::plogis(p$a[i[m]] * (th - p$b[i[m]])), log = TRUE), z))
    if (w == "irt") return(log(sum(exp(lp)) * step))
    centre <- switch(w, null = p$cc * th, latreg = p$b2 * d$x[j] + p$cc * z, latent = p$b2 * d$x[j] + p$cc * th, cross = 0 * th)
    sv <- sqrt(p$v)
    rho <- p$rho %||% numeric(d$J)
    M <- vapply(z, function(u) {
      ze <- centre + sv * u
      lp + stats::dnorm(u, log = TRUE) + rowSums(vapply(seq_along(r), \(m) stats::dnorm(d$lt[r[m]], p$lam[i[m]] - ze - rho[i[m]] * th,
        sqrt(p$s2[i[m]]), log = TRUE), z))
    }, z)
    top <- max(M)
    top + log(sum(exp(M - top)) * step^2)
  }, numeric(1))
}

birt_small <- function(w, N = 8, J = 3) {
  d <- birt_data(w)
  keep <- d$person <= N & d$item <= J
  d[c("person", "item", "y", "lt")] <- lapply(d[c("person", "item", "y", "lt")], \(x) x[keep])
  d$x <- d$x[seq_len(N)]
  d$N <- N
  d$J <- J
  Filter(\(x) length(x) > 0, d)
}
