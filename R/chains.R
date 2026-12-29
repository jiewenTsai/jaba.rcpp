# 幾條鏈、起始值、稀釋、逐次平均、進度與接著跑 ---------------------------------------------
# cond_gibbs() 與 cond_fit() 都走 gibbs_chains()，所以同樣的亂數種子給同樣的抽樣值。

# 設定檢查過、補上預設值。o 是使用者給的設定（沒給的沒有或是 NULL）
gibbs_settings <- function(cm, o, n_iter = NULL, n_burn = NULL) {
  whole <- function(x, name, least) {
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < least || x != round(x)) {
      stop(sprintf("jaba: `%s` must be one whole number, %d or more", name, least), call. = FALSE)
    }
    as.integer(x)
  }
  s <- list(n_iter = whole(n_iter %||% 2000, "n_iter", 1L), n_burn = whole(n_burn %||% 1000, "n_burn", 0L),
    thin = whole(o$thin %||% 1, "thin", 1L), monitor = o$monitor %||% setdiff(named_vars(cm), cm$cml$excluded),
    rng = match.arg(o$rng %||% "stream", c("stream", "r")), mh = match.arg(o$mh %||% "newton", c("newton", "rw")),
    moves = o$moves %||% TRUE, keep_mean = o$keep_mean, keep_burn = isTRUE(o$keep_burn),
    progress = isTRUE(o$progress))
  check_kept(s$n_iter, s$thin)
  check_monitor(cm, s$monitor, "monitor")
  check_monitor(cm, s$keep_mean, "keep_mean")
  s
}

# 後驗的標準差、R-hat 至少要兩次抽樣
check_kept <- function(n_iter, thin) {
  kept <- n_iter %/% thin
  if (kept < 2) {
    stop(sprintf("jaba: n_iter = %d with thin = %d keeps %d draw%s of each chain; at least 2 are needed", as.integer(n_iter), as.integer(thin),
      as.integer(kept), if (kept == 1) "" else "s"), call. = FALSE)
  }
}

check_monitor <- function(cm, vars, arg) {
  choices <- setdiff(named_vars(cm), cm$cml$excluded)
  bad <- setdiff(vars, choices)
  if (length(bad) == 0) return(invisible())
  stop(sprintf("jaba: `%s` in `%s` is not an estimated variable.%s The variables are: %s", bad[1], arg, did_you_mean(bad[1], choices),
    paste(choices, collapse = ", ")), call. = FALSE)
}

check_count <- function(chains) {
  if (!is.numeric(chains) || length(chains) != 1L || !is.finite(chains) || chains < 1 || chains != round(chains)) {
    stop("jaba: `chains` must be one whole number, 1 or more", call. = FALSE)
  }
  as.integer(chains)
}

# 每條鏈跑一次 run(init, k)，再合起來
run_chains <- function(cm, init, chains, run, random = TRUE, plan = NULL) {
  chains <- check_count(chains)
  first <- chain_inits(cm, init, chains, random, plan)
  fits <- lapply(seq_len(chains), \(k) run(first(k), k))
  fits <- warn_slow(fits)
  if (chains == 1L) fits[[1]] else gibbs_combine(fits)
}

gibbs_chains <- function(cm, plan, s, init, chains, custom = list(), callbacks = list()) {
  from <- cm
  if (is.null(init) || is.list(init) && !is.null(names(init)) || identical(init, "random")) {
    from$values <- flat_start(cm, plan, if (is.list(init)) names(init))
  }
  # flat() 先驗的起始值由資料決定。給了一部分起始值時，其他的也是
  if (!identical(from$values, cm$values) && !inherits(init, c("jaba_cond_ecm", "jaba_cond_gibbs"))) {
    if (is.list(init)) init <- utils::modifyList(from$values[cm$est_vars], init) else if (is.null(init) && chains == 1L) init <- from$values[cm$est_vars]
  }
  run_chains(from, init, chains, \(init, k) gibbs_run(cm, plan, s, init, custom, callbacks, c(k, chains)), plan = plan)
}

# ---- 起始值 -----------------------------------------------------------------------------

# 回傳函數：第 k 條鏈的起始值（NULL 是模型自己的起始值）。
# 亂數在每條鏈開始之前才用。random = FALSE：沒給 init 時每條鏈都從同一點出發（collapse = TRUE 從眾數出發）
chain_inits <- function(cm, init, chains, random = TRUE, plan = NULL) {
  spread <- if (is.null(init) && chains > 1L && random || identical(init, "random")) start_spread(cm, plan %||% cond_plan(cm), cm$values)
  if (is.null(init)) {
    if (chains == 1L || !random) return(\(k) NULL)
    return(\(k) random_start(cm, spread))
  }
  if (is.character(init)) {
    if (!identical(init, "random")) stop("jaba: `init` must be \"random\", a fit, or a list of starting values", call. = FALSE)
    return(\(k) random_start(cm, spread))
  }
  if (inherits(init, fit_classes)) return(fit_starts(cm, init, chains))
  if (!is.list(init)) stop("jaba: `init` must be \"random\", a fit, or a list of starting values", call. = FALSE)
  if (is_per_chain(init)) {
    if (length(init) != chains) {
      stop(sprintf("jaba: `init` holds %d sets of starting values but `chains` is %d", length(init), chains), call. = FALSE)
    }
    return(\(k) init[[k]])
  }
  \(k) init
}

# 每條鏈一組：沒有名稱的 list，每個元素是 list
is_per_chain <- function(init) {
  is.list(init) && is.null(names(init)) && length(init) > 0L && all(vapply(init, is.list, logical(1)))
}

# 模型的起始值在無界尺度上加擾動。沒有範圍的變數擾動多少看 spread（start_spread()），和資料的單位無關。類別變數與機率向量在不讓密度變成 0 時也換掉
random_start <- function(cm, spread = list(), sd = 0.5) {
  tidy <- function(values) {
    values <- enforce_fixed(cm, values)
    for (v in names(cm$ordered)) values[[v]][] <- sort_along(values[[v]], cm$ordered[[v]]$axis)
    values
  }
  for (discrete in c(TRUE, FALSE)) for (i in 1:10) {
    values <- tidy(jitter_values(cm, cm$values, include_discrete = discrete, sd = sd, spread = spread))
    if (isTRUE(is.finite(suppressWarnings(full_logjoint(cm, values))))) return(values)
  }
  cm$values
}

# 從另一次擬合出發。只有一條鏈時就是那個點，好幾條時加上標準誤大小的擾動
fit_starts <- function(cm, fit, chains) {
  check_same_model(cm, fit$cm)
  if (inherits(fit, "jaba_cond_gibbs")) {
    last <- lapply(fit$resume$chains, \(x) x$state$values)
    if (length(last) == 0) last <- list(fit$values)
    if (is.null(last[[1]])) stop("jaba: this result holds no state to start from; give a named list of starting values in `init`", call. = FALSE)
    return(\(k) last[[(k - 1L) %% length(last) + 1L]][cm$est_vars])
  }
  if (length(fit[["collapse"]]$cm$cml) > 0 || inherits(fit, "jaba_cond_cml")) {
    stop("jaba: a conditional likelihood fit cannot start the sampler; give a named list of starting values in `init`", call. = FALSE)
  }
  at <- fit$values[cm$est_vars]
  spread <- lapply(at, \(x) numeric(length(x)))
  latent <- fit$setup$latent
  if (length(latent) > 0 && is.numeric(fit$eap) && length(fit$eap) == length(unlist(at[latent]))) {
    from <- 0
    for (v in latent) {
      e <- from + seq_along(at[[v]])
      at[[v]][] <- fit$eap[e]
      spread[[v]] <- fit$psd[e]
      from <- max(e)
    }
  }
  at <- enforce_fixed(cm, replace(cm$values, names(at), at))
  if (chains == 1L) return(\(k) at[cm$est_vars])
  se <- tryCatch(suppressWarnings(cond_se(fit)$se), error = function(e) NULL)
  for (v in names(se)) if (length(se[[v]]) == length(spread[[v]])) spread[[v]] <- as.vector(se[[v]])
  \(k) {
    for (v in cm$est_vars) {
      d <- cm$ir$decls[[defining_decl(cm, v)]]
      if (d$dist %in% vec_dists || is_discrete_var(cm, v)) next
      s <- elem_support(cm, defining_decl(cm, v))
      x <- as.vector(at[[v]])
      u <- to_free(x, s)
      # 無界尺度上的標準誤：dx/du 除掉
      size <- spread[[v]] / exp(log_jacobian(u, s))
      size[!is.finite(size)] <- 0
      u[!is.finite(u)] <- 0
      at[[v]][] <- from_free(u + pmin(size, 2) * stats::rnorm(length(u)), s)
    }
    at <- enforce_fixed(cm, at)
    for (v in names(cm$ordered)) at[[v]][] <- sort_along(at[[v]], cm$ordered[[v]]$axis)
    at[cm$est_vars]
  }
}

# `init = ` 收的擬合
fit_classes <- c("jaba_cond_ecm", "jaba_cond_gibbs")

# init 是擬合時取出它的估計值（cond_ecm()、cond_newton()），其他原樣傳回
fit_values <- function(cm, init) {
  if (!inherits(init, fit_classes)) return(init)
  check_same_model(cm, init$cm)
  init$values[intersect(names(init$values), cm$est_vars)]
}

# 起點的擬合要是同一個模型、同一份資料
check_same_model <- function(cm, other) {
  a <- cm$source
  b <- other$source
  if (is.null(a) || is.null(b)) return(invisible())
  what <- NULL
  for (v in union(names(a$data), names(b$data))) {
    if (isTRUE(all.equal(a$data[[v]], b$data[[v]], check.attributes = FALSE))) next
    what <- sprintf("its data are different (`%s`)", v)
    break
  }
  if (is.null(what) && !identical(deparse(a$model$expr), deparse(b$model$expr))) what <- "it is from another model"
  if (is.null(what)) return(invisible())
  stop(sprintf("jaba: this fit cannot be used as `init`: %s. To use some of its values, give a named list: init = fit$values[c(\"a\", \"b\")]", what),
    call. = FALSE)
}

# ---- 逐次平均（keep_mean） -----------------------------------------------------------------
# 每條鏈的個數、平均與離均差平方和（Welford）。每次掃描都算，不受 thin 影響

mean_start <- function(cm, vars, values) {
  lapply(stats::setNames(vars, vars), \(v) list(n = 0, mean = numeric(length(values[[v]])), ss = numeric(length(values[[v]]))))
}

mean_add <- function(acc, values) {
  for (v in names(acc)) {
    a <- acc[[v]]
    x <- as.vector(values[[v]])
    n <- a$n + 1
    d <- x - a$mean
    m <- a$mean + d / n
    acc[[v]] <- list(n = n, mean = m, ss = a$ss + d * (x - m))
  }
  acc
}

# 兩條鏈的合起來
mean_pool <- function(a, b) {
  n <- a$n + b$n
  d <- b$mean - a$mean
  list(n = n, mean = a$mean + d * b$n / n, ss = a$ss + b$ss + d^2 * a$n * b$n / n)
}

mean_result <- function(cm, acc) {
  lapply(stats::setNames(names(acc), names(acc)), \(v) {
    a <- acc[[v]]
    data.frame(mean = a$mean, sd = sqrt(a$ss / max(a$n - 1, 1)), row.names = elem_names(v, length(a$mean), cm))
  })
}

# ---- 合併 -------------------------------------------------------------------------------

# 幾條鏈合成一個結果：draws 一條接一條，chain 記每列是哪一條。其餘欄位用第一條的，
# 逐人的 eap 與 psd、mean 把各鏈合起來（psd 是鏈內變異的平均加上鏈間 eap 的變異）
gibbs_combine <- function(fits) {
  out <- fits[[1]]
  n <- vapply(fits, \(f) nrow(f$draws), integer(1))
  out$draws <- do.call(rbind, lapply(fits, \(f) f$draws))
  out$chain <- rep(seq_along(fits), n)
  if (!is.null(out$burn)) {
    out$burn_chain <- rep(seq_along(fits), vapply(fits, \(f) nrow(f$burn), integer(1)))
    out$burn <- do.call(rbind, lapply(fits, `[[`, "burn"))
  }
  out$n_chains <- length(fits)
  if (length(fits) > 1L && is.numeric(out$eap) && is.numeric(out$psd) && all(n == n[1])) {
    eap <- vapply(fits, \(f) as.vector(f$eap), numeric(length(out$eap)))
    psd <- vapply(fits, \(f) as.vector(f$psd), numeric(length(out$psd)))
    eap <- matrix(eap, ncol = length(fits))
    psd <- matrix(psd, ncol = length(fits))
    centre <- rowMeans(eap)
    pooled <- sqrt(rowMeans(psd^2) + rowMeans((eap - centre)^2))
    out$eap[] <- centre
    out$psd[] <- pooled
  }
  if (!is.null(out$resume)) {
    out$resume$chains <- lapply(fits, \(f) f$resume$chains[[1]])
    if (!is.null(out$mean)) {
      acc <- lapply(out$resume$chains, `[[`, "mean_acc")
      out$mean <- mean_result(out$cm, Reduce(\(a, b) Map(mean_pool, a, b), acc))
    }
  }
  if (!is.null(out$records)) out$records <- lapply(fits, `[[`, "records")
  out
}

# collapse = TRUE 與寫出來的程式沒有自己的 thin：抽完再取
thin_draws <- function(fit, thin) {
  if (thin > 1) fit$draws <- fit$draws[seq(thin, nrow(fit$draws), by = thin), , drop = FALSE]
  fit
}

# ---- 進度 -------------------------------------------------------------------------------

# 每秒最多印一次，寫在同一行（標準錯誤）。短的跑不印
progress_printer <- function(which, total, burn) {
  t0 <- last <- proc.time()[[3]]
  shown <- FALSE
  function(i) {
    now <- proc.time()[[3]]
    if (i < total && now - last < 1) return(invisible())
    if (i == total && !shown) return(invisible())
    last <<- now
    shown <<- TRUE
    left <- (now - t0) / i * (total - i)
    cat(sprintf("\r%-70s", progress_line(which, i, total, burn, left)), if (i == total) "\n", sep = "", file = stderr())
  }
}

progress_line <- function(which, i, total, burn, left) {
  sprintf("chain %d of %d: %3.0f%%%s, %s left", as.integer(which[1]), as.integer(which[2]), 100 * i / total, if (i <= burn) " (burn-in)" else "",
    if (left >= 90) sprintf("%.0f min", left / 60) else sprintf("%.0f s", left))
}

# ---- 接著跑 -----------------------------------------------------------------------------

#' Run more sweeps of a Gibbs fit
#'
#' Continues every chain from its last state and appends the draws. There is
#' no new burn-in, and the step sizes stay as they were. With one chain and an
#' unbroken random number stream the result is the same as one longer run.
#'
#' @param fit Draws from [cond_gibbs()] or [cond_fit()].
#' @param n_iter Number of additional sweeps of each chain.
#' @param progress Print the progress (see [cond_gibbs()]).
#' @return The fit with more draws. `accept` counts all sweeps.
#' @examples
#' \dontrun{
#' fit <- cond_gibbs(cm, chains = 2)
#' cond_convergence(fit)
#' fit <- cond_continue(fit, 4000)
#' }
#' @export
cond_continue <- function(fit, n_iter, progress = interactive()) {
  if (!inherits(fit, "jaba_cond_gibbs")) stop("jaba: `fit` must come from cond_gibbs() or cond_fit()", call. = FALSE)
  r <- fit$resume
  if (is.null(r)) {
    stop("jaba: this fit cannot be continued. Draws with collapse = TRUE and draws of a written program keep no state; run it again with a larger `n_iter`",
      call. = FALSE)
  }
  s <- r$settings
  s$n_iter <- n_iter
  s <- gibbs_settings(fit$cm, utils::modifyList(s, list(thin = 1L, progress = progress)), n_iter, 0)
  s$thin <- r$settings$thin
  n <- length(r$chains)
  chain <- fit$chain %||% rep(1L, nrow(fit$draws))
  old <- if (n > 1) fit$records else list(fit$records)
  fits <- lapply(seq_len(n), \(k) {
    more <- gibbs_run(fit$cm, fit$plan, s, custom = r$custom, callbacks = r$callbacks, which = c(k, n), resume = r$chains[[k]])
    more$draws <- rbind(fit$draws[chain == k, , drop = FALSE], more$draws)
    if (!is.null(more$records)) more$records <- append_records(old[[k]], more$records)
    more$resume$settings <- r$settings
    if (!is.null(fit$burn)) more$burn <- fit$burn[(fit$burn_chain %||% rep(1L, nrow(fit$burn))) == k, , drop = FALSE]
    more
  })
  fits <- warn_slow(fits)
  out <- if (n == 1) fits[[1]] else gibbs_combine(fits)
  g <- attr(fit, "jaba_graph")
  if (is.null(g)) return(out)
  if (!is.null(fit$alignment)) out <- align_fit(out, g)
  structure(out, class = class(fit), jaba_graph = g)
}

append_records <- function(a, b) {
  for (v in names(b)) {
    x <- a[[v]]
    y <- b[[v]]
    b[[v]] <- if (is.null(x)) y else if (v == "person_fit" && is.data.frame(x)) person_fit_pool(x, y) else if (is.matrix(x) && is.matrix(y) && ncol(x) == ncol(y)) rbind(x, y) else c(x, y)
  }
  c(a[setdiff(names(a), names(b))], b)
}
