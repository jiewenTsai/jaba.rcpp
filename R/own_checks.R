# 自己寫的掃描與 EM 的檢查：cond_geweke() 的 prior / simulate，cond_check_ecm() 給 cond_em() 的結果

# 沒有宣告模型的 Geweke 檢定。prior(ctx) 與 simulate(ctx) 各回傳一份參數與一份資料
geweke_own <- function(steps, data, prior, simulate, n_iter, n_forward, n_warmup, max_elem, n_starts) {
  steps <- check_own_steps(steps)
  for (f in list(list(prior, "prior"), list(simulate, "simulate"))) {
    if (!is.function(f[[1]]) || length(formals(f[[1]])) < 1) {
      stop(sprintf("jaba: for your own steps, `%s` must be a function of `ctx` that returns a named list of %s", f[[2]],
        if (f[[2]] == "prior") "parameters, drawn from the prior" else "data, drawn given ctx$values"), call. = FALSE)
    }
  }
  named <- \(x, what) if (!is.list(x) || length(x) == 0 || is.null(names(x))) stop(sprintf("jaba: `%s` must return a named list", what), call. = FALSE)
  ctx <- new_ctx(own_model(list(.start = 0), data), NULL, "gibbs")
  first <- prior(ctx)
  named(first, "prior")
  own <- own_model(first, data[setdiff(names(data), names(first))])
  ctx <- new_ctx(own, NULL, "gibbs")
  # 每次換資料都寫進同一個環境，步驟從 ctx$data 讀到的就是新的
  ctx$data <- list2env(data, parent = emptyenv())
  ctx$n_iter <- n_iter
  ctx$n_burn <- n_warmup
  new_data <- function(values) {
    ctx$values <- values
    x <- simulate(ctx)
    named(x, "simulate")
    for (v in names(x)) assign(v, x[[v]], envir = ctx$data)
  }
  new_start <- function() {
    x <- prior(ctx)
    if (!identical(names(x), own$est_vars) || !identical(lengths(x), lengths(own$values))) {
      stop("jaba: `prior` must return the same variables with the same lengths every time", call. = FALSE)
    }
    x
  }
  g <- \(values) unlist(lapply(values[own$est_vars], \(x) if (length(x) > max_elem) mean(x) else as.vector(x)), use.names = FALSE)
  labels <- unlist(lapply(own$est_vars, \(v) if (length(first[[v]]) > max_elem) sprintf("mean(%s)", v) else elem_names(v, length(first[[v]]))))
  same <- function(name, values) values
  sweep <- function(values) {
    for (s in names(steps)) values <- run_own_step(ctx, own, s, steps[[s]], values, same)
    values
  }
  forward <- matrix(t(vapply(seq_len(n_forward), \(i) g(new_start()), numeric(length(labels)))), n_forward)
  values <- new_start()
  new_data(values)
  ctx$burn <- TRUE
  for (it in seq_len(n_warmup)) {
    ctx$iter <- it
    values <- sweep(values)
    new_data(values)
  }
  ctx$burn <- FALSE
  part <- ceiling(seq_len(n_iter) * n_starts / n_iter)
  chain <- matrix(NA_real_, n_iter, length(labels))
  for (it in seq_len(n_iter)) {
    ctx$iter <- n_warmup + it
    if (it == 1 || part[it] != part[it - 1]) {
      values <- new_start()
      new_data(values)
    }
    values <- sweep(values)
    new_data(values)
    chain[it, ] <- g(values)
  }
  geweke_table(forward, chain, labels, part)
}

# cond_em() 的結果：每個步驟、梯度、optim()、別的起始值
check_em <- function(fit, n_start) {
  a <- fit$algorithm
  own <- own_model(fit$values, a$data)
  blocks <- lapply(own$est_vars, \(v) list(var = v, n_elem = length(own$values[[v]]), update = "own",
    support = if (v %in% fit$positive) c(0, Inf) else c(-Inf, Inf)))
  ctx <- new_ctx(own, NULL, "ecm")
  side <- new_ctx(own, NULL, "ecm")
  value_at <- function(values) {
    side$values <- values
    a$loglik(side) + if (is.null(a$log_prior)) 0 else a$log_prior(side)
  }
  same <- function(name, values) values
  s <- free_space(blocks, fit$values)
  top <- value_at(fit$values)
  objective <- function(u) {
    x <- suppressWarnings(tryCatch(value_at(ecm_unpack(blocks, u, fit$values)), error = \(e) NA_real_))
    if (is.finite(x)) x else -1e300
  }
  away <- function(sd) ecm_unpack(blocks, s$u + stats::rnorm(length(s$u), 0, sd), fit$values)
  small <- 1e-6 * (1 + abs(top))
  # 一次迭代裡，從同一個 E 步出發的每個 M 步之後，目標函數都不低於迭代開始時
  drop <- 0
  where <- ""
  for (i in seq_len(max(n_start, 1))) {
    values <- away(0.3)
    from <- value_at(values)
    if (!is.finite(from)) next
    ctx$iter <- i
    for (name in names(a$steps)) {
      values <- run_own_step(ctx, own, name, a$steps[[name]], values, same)
      now <- value_at(values)
      fall <- if (is.finite(now)) from - now else Inf
      if (fall > max(drop, small)) {
        drop <- fall
        where <- sprintf("after step `%s`", name)
      }
    }
  }
  opt <- tryCatch(stats::optim(s$u, objective, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14, maxit = 500)),
    error = \(e) NULL)
  gain <- if (is.null(opt)) NA_real_ else opt$value - top
  starts <- list(gain = NA_real_, detail = "not run")
  if (n_start > 0) {
    runs <- lapply(seq_len(n_start), \(i) tryCatch(suppressWarnings(cond_em(away(0.5), a$steps, a$loglik, a$data, a$log_prior, fit$positive,
      se = FALSE, tol = a$tol, max_iter = a$max_iter)), error = \(e) NULL))
    value <- vapply(runs, \(f) if (is.null(f)) NA_real_ else utils::tail(f$objective, 1), numeric(1))
    if (any(is.finite(value))) {
      best <- which.max(value)
      higher <- value[best] - top > max(1e-3, small)
      starts <- list(gain = value[best] - top, better = if (higher) runs[[best]]$values,
        detail = if (higher) "a start ends higher: run cond_em() again with init = attr(x, \"better\")" else
          sprintf("%d of %d starts end at the same height", sum(abs(value - top) <= max(1e-3, small), na.rm = TRUE), n_start))
    } else starts$detail <- "no start gave a finite objective"
  }
  g <- max(fit$gain)
  out <- data.frame(check = c("steps", "gradient", "optim_gain", "starts"), worst = c(0 - drop, g, gain, starts$gain),
    limit = c(-small, 0.005, max(1e-4, small), max(1e-3, small)))
  out$passed <- c(drop <= small, g <= 0.005, gain <= max(1e-4, small), starts$gain <= max(1e-3, small))
  out$detail <- c(where, paste("largest at", fit$names[which.max(fit$gain)]), "", starts$detail)
  out <- as_cond_check(out, title = sprintf("Checks of a cond_em() fit (converged = %s)", fit$converged))
  attr(out, "better") <- starts$better
  out
}
