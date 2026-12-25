# 估計值剛好在參數的折點上 ----------------------------------------------------------------
#
# pmin(a, 1)、abs(b)、pmax(q[item], k) 這種式子，極大點常常就在折點上：概似要 a 變大，先驗把 a 拉回剛好 1。那裡左右兩邊
# 的斜率不同，沒有二階導數，差分得到的「曲率」是斜率的差除以步長，只跟步長有關。所以標準誤是 NA（cond_se()），
# 也不能說它還在往無限遠跑（ecm_downhill()）。
# 只看式子裡在會轉折的函數裡面的參數（bend_heads()），其他模型不多花時間。

# 出現在會轉折的函數裡面的參數
bend_params <- function(cm, params) {
  exprs <- unlist(lapply(seq_along(cm$ir$decls), \(k) if (identical(cm$ir$decls[[k]]$type, "stoch")) decl_exprs(cm, k)), recursive = FALSE)
  Filter(\(v) any(vapply(exprs, \(e) length(bend_heads(e, v)) > 0, logical(1))), params)
}

# f 是一個座標的目標函數（0 是估計值，t 用那個座標的單位）。估計值在折點上時是 TRUE。
# 二階差分在平滑的地方和步長的平方成正比，在折點上和步長成正比：步長縮成三分之一，前者剩 1/9，後者剩 1/3。
# ECM 停的地方可以離折點一點點，比最小的步長還遠，差分就看不到：那時斜率還很大，先在附近找到最高的點再看
on_crease <- function(f, linear = TRUE) {
  value <- \(t) tryCatch(suppressWarnings(f(t)), error = function(e) NA_real_)
  look <- function(at) {
    f0 <- value(at)
    second <- \(t) c(value(at - t), value(at + t))
    drop <- \(y) abs(2 * f0 - sum(y))
    noise <- 1e4 * .Machine$double.eps * (1 + abs(f0))
    # 目標函數兩邊合起來低 0.1 上下的步長，大約是 0.3 個標準誤
    t <- 0.1
    lo <- 0
    hi <- Inf
    for (i in 1:40) {
      d <- drop(second(t))
      if (is.finite(d) && d >= 0.03 && d <= 0.3) break
      if (is.finite(d) && d < 0.03) lo <- t else hi <- t
      cap <- if (linear) 1e12 else 2
      if (lo >= cap || hi < 1.01 * lo) break
      new <- if (is.finite(d) && d > noise) t * min(max(sqrt(0.1 / d), 1e-3), 1e3) else if (is.finite(d)) 30 * t else t / 30
      if (new <= lo || new >= hi) new <- if (lo > 0 && is.finite(hi)) sqrt(lo * hi) else if (lo > 0) 10 * lo else hi / 10
      t <- min(new, cap)
    }
    steps <- t / 3^(0:3)
    pairs <- lapply(steps, second)
    d <- vapply(pairs, drop, numeric(1))
    if (!all(is.finite(d))) return(list(bent = FALSE, gain = 0, width = t))
    small <- pairs[[4]]
    slope <- (small[2] - small[1]) / (2 * steps[4])
    list(bent = any(d[3:4] > 0.15 * d[2:3] & d[2:3] > noise), gain = if (d[4] > noise) slope^2 / (2 * d[4] / steps[4]^2) else 0, width = t)
  }
  here <- look(0)
  if (here$bent) return(TRUE)
  if (!isTRUE(here$gain > 1e-3)) return(FALSE)
  top <- tryCatch(suppressWarnings(stats::optimize(\(t) max(value(t), -1e300, na.rm = TRUE), c(-1, 1) * here$width, maximum = TRUE,
    tol = 1e-5 * here$width))$maximum, error = function(e) 0)
  look(top)$bent
}

# 自由座標裡停在折點上的。at：只看這些座標
crease_coords <- function(objective, v0, unit, linear, at) {
  out <- logical(length(v0))
  for (i in at) out[i] <- on_crease(\(t) objective(replace(v0, i, v0[i] + t * unit[i])), linear[i])
  out
}

# curves 是 frame_curves() 的結果：給的時候看差分走的那一步裡面有沒有折點（步長縮成五分之一，曲率就變小）
frame_creases <- function(fit, fr, curves = NULL) {
  out <- logical(fr$p)
  if (fit_has_kinks(fit)) return(out)
  at <- which(coordinate_vars(fr$names) %in% bend_params(fr$cm, fr$setup$params))
  if (length(at) == 0) return(out)
  linear <- unlist(lapply(fr$blocks, free_is_linear))[fr$free]
  objective <- if (is.null(fr$point)) fr$objective else \(v) fr$point(v)$value
  if (!is.null(curves)) {
    top <- objective(fr$v0)
    for (i in at[!curves$flat[at]]) {
      bend <- \(t) abs(2 * top - objective(replace(fr$v0, i, fr$v0[i] + t)) - objective(replace(fr$v0, i, fr$v0[i] - t))) / t^2
      out[i] <- curves$open[i] || isTRUE(bend(curves$size[i]) > 1.1 * bend(curves$size[i] / 5) + 1e4 * .Machine$double.eps * (1 + abs(top)) / curves$size[i]^2)
    }
    return(out)
  }
  crease_coords(objective, fr$v0, fr$unit, linear, at)
}

# 目標函數除了元素自己的先驗以外，在目前的值附近怎麼走都不變：pmax(s, 0.6) 的 s 比 0.6 小很多。
# rest(var, u) 是拿掉 var 自己的先驗的目標函數
no_effect_here <- function(rest, u, vars, at) {
  Filter(\(i) {
    f <- tryCatch(vapply(c(0, -0.1, 0.1), \(t) rest(vars[i], replace(u, i, u[i] + t)), numeric(1)), error = function(e) NA_real_)
    all(is.finite(f)) && all(abs(f - f[1]) <= 1e-12 * (1 + abs(f[1])))
  }, at)
}
