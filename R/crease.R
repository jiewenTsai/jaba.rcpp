# 估計值剛好在參數的折點上 ----------------------------------------------------------------
#
# pmin(a, 1)、abs(b)、pmax(q[item], k) 這種式子，極大點常常就在折點上：概似要 a 變大，先驗把 a 拉回剛好 1。那裡左右兩邊
# 的斜率不同，沒有二階導數，差分得到的「曲率」是斜率的差除以步長，只跟步長有關。所以標準誤是 NA（cond_se()），
# 也不能說它還在往無限遠跑（ecm_downhill()）。
# 只看式子裡在可能轉折的函數裡面的參數（may_bend()），其他模型不多花時間。

# 出現在可能轉折的函數裡面的參數
bend_params <- function(cm, params, test = may_bend) {
  exprs <- unlist(lapply(seq_along(cm$ir$decls), \(k) if (identical(cm$ir$decls[[k]]$type, "stoch")) decl_exprs(cm, k)), recursive = FALSE)
  Filter(\(v) any(vapply(exprs, \(e) test(e, v), logical(1))), params)
}

# f 是一個座標的目標函數（0 是估計值，t 用那個座標的單位）。估計值在折點上時是 TRUE。
# 二階差分在平滑的地方和步長的平方成正比，在折點上和步長成正比：步長縮成三分之一，前者剩 1/9，後者剩 1/3。
# ECM 停的地方可以離折點一點點，比最小的步長還遠，差分就看不到：那時斜率還很大，先在附近找到最高的點再看（climb）
on_crease <- function(f, linear = TRUE, climb = TRUE) {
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
    # 弱的折點（兩邊斜率只差一點）在最小的那一步上才剛看得到，再小一步更明顯。折點在旁邊時，再小一步就回到 1/9
    weak <- d[4] > 100 * noise && d[4] > 0.12 * d[3] && isTRUE(drop(second(steps[4] / 3)) > 0.12 * d[4])
    # 剛好在 pmin(a, 1) 的 1 到頂：兩邊的斜率都是 0，一邊有曲率、另一邊是平的。二階差分在每個步長都是兩邊的平均，
    # 看不出來，要看兩邊的差。平滑的函數，這個差去掉斜率後和步長的三次方成正比，這裡小到看不見
    odd <- vapply(pairs, \(y) y[2] - y[1], numeric(1))
    uneven <- d[4] > 100 * noise && abs(odd[3] - 3 * odd[4]) > 0.3 * 6 * d[4]
    list(bent = any(d[3:4] > 0.15 * d[2:3] & d[2:3] > noise) || weak || uneven, gain = if (d[4] > noise) slope^2 / (2 * d[4] / steps[4]^2) else 0, width = t)
  }
  here <- look(0)
  if (here$bent) return(TRUE)
  if (!climb || !isTRUE(here$gain > 1e-3)) return(FALSE)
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

# 每個座標是 "bend"（估計值在折點上，或近到差分的步長裡面有折點）、"flat"（在平的一段上，對目標函數沒有作用）或 ""。
# curves 是 frame_curves() 的結果。大多數的座標離折點很遠：走 0.3 個標準誤的曲率和差分的曲率（0.02 個標準誤）一樣，
# 斜率也是 0，中間就沒有折點，只多算兩次。不一樣的才仔細找（on_crease()）。
# at_top = FALSE：值不在極大點上（檢定的虛無值），斜率不是 0，只看那一點
frame_creases <- function(fit, fr, curves, at_top = TRUE) {
  out <- character(fr$p)
  if (fit_has_kinks(fit)) return(out)
  vars <- coordinate_vars(fr$names)
  maybe <- bend_params(fr$cm, fr$setup$params)
  at <- which(vars %in% maybe)
  if (length(at) == 0) return(out)
  # 名稱就看得出有轉折的（pmin()）。曲率不像拋物線時，這些算在折點上，其他的可能真的往無限遠跑
  known <- vars %in% bend_params(fr$cm, maybe, bends)
  linear <- unlist(lapply(fr$blocks, free_is_linear))[fr$free]
  objective <- if (is.null(fr$point)) fr$objective else \(v) fr$point(v)$value
  top <- objective(fr$v0)
  tiny <- 1e-14 * (1 + abs(top))
  noise <- 1e4 * .Machine$double.eps * (1 + abs(top))
  for (i in at) {
    f <- \(t) tryCatch(suppressWarnings(objective(replace(fr$v0, i, fr$v0[i] + t))), error = function(e) NA_real_)
    bend <- \(t) abs(2 * top - f(t) - f(-t)) / t^2
    curv <- curves$curv[i]
    if (!curves$flat[i] && !curves$open[i] && isTRUE(curv > 0)) {
      t <- sqrt(0.1 / curv)
      if (linear[i] || t <= 2) {
        side <- c(f(-t), f(t))
        wide <- (2 * top - sum(side)) / t^2
        gain <- if (at_top) (side[2] - side[1])^2 / (8 * wide * t^2) else 0
        if (isTRUE(abs(wide / curv - 1) < 0.1 && gain < 1e-3)) next
      }
    }
    if (all(abs(c(f(-0.01 * fr$unit[i]), f(0.01 * fr$unit[i])) - top) <= tiny, na.rm = FALSE) %in% TRUE) {
      out[i] <- "flat"
    } else if (on_crease(\(t) f(t * fr$unit[i]), linear[i], at_top) || !curves$flat[i] &&
      (curves$open[i] && known[i] && !fr$names[i] %in% fit$running_away || !curves$open[i] && isTRUE(bend(curves$size[i]) > 1.1 * bend(curves$size[i] / 5) + noise / curves$size[i]^2))) {
      out[i] <- "bend"
    }
  }
  out
}

# 變數 v 的哪些元素動一動（0.01），概似的式子沒有一列會變，回傳名稱。只算式子，很快。積分變數可能剛好是 0，換成別的數
flat_elements <- function(fit, v) {
  cm <- fit$cm
  b <- fit$plan[[v]]
  n <- length(fit$values[[v]])
  if (block_n_free(b) != n) return(character())
  values <- fit$values
  for (w in cm$latent$quadrature) values[[w]][] <- 0.3 + 0.7 * sin(seq_along(values[[w]]))
  reads <- var_reads(cm, v)
  decl <- cm$ir$row_decl[reads$row]
  moved <- logical(n)
  for (k in intersect(unique(decl), fit$setup$active_decls)) {
    if (cm$ir$decls[[k]]$target %in% fit$setup$params) next
    rows <- reads$row[decl == k]
    elem <- reads$elem[decl == k]
    at <- function(t) {
      x <- values
      x[[v]][] <- from_free(to_free(as.numeric(values[[v]]), b$support) + t, b$support)
      lapply(Filter(\(e) reads_any(e, v), decl_exprs(cm, k)), \(e) eval_decl(cm, k, e, x))
    }
    same <- tryCatch(suppressWarnings({
      now <- at(0)
      Reduce(`&`, lapply(c(-0.01, 0.01), \(t) Reduce(`&`, Map(\(x, y) (x == y) %in% TRUE, now, at(t)))))
    }), error = function(e) FALSE)
    if (length(same) != cm$ir$decls[[k]]$n_rows) return(character())
    moved[elem[!same[match(rows, which(cm$ir$row_decl == k))]]] <- TRUE
  }
  flat <- !moved & rep_len(b$free %||% TRUE, n) & likelihood_reads(cm, fit$setup, b)
  if (any(flat)) block_names(b, n)[flat] else character()
}

# 目標函數除了元素自己的先驗以外，在目前的值附近怎麼走都不變：pmax(s, 0.6) 的 s 比 0.6 小很多。
# rest(var, u) 是拿掉 var 自己的先驗的目標函數
no_effect_here <- function(rest, u, vars, at) {
  Filter(\(i) {
    f <- tryCatch(vapply(c(0, -0.01, 0.01), \(t) rest(vars[i], replace(u, i, u[i] + t)), numeric(1)), error = function(e) NA_real_)
    all(is.finite(f)) && all(abs(f - f[1]) <= 1e-14 * (1 + abs(f[1])))
  }, at)
}
