# 同一個模型再建一次：資料換掉一部分，或式子多一項。cond_model() 把收到的東西留在 cm$source。

# 管線裡的修飾詞：dist(...) |> fix(...) 的 dist(...) 是它們的第一個參數
dsl_modifiers <- c("fix", "tie", "ordered", "cut", "censor", "manifest", "quadrature", "grid", "laplace", "enumerate", "vi", "latent", "integrate")

# data 蓋過原來的資料（NULL 拿掉一項）。model 是新的模型，或由舊模型得到新模型的函數。
# values 給起始值：名稱與長度都對得上的變數才用
rebuild_model <- function(cm, data = list(), model = NULL, inits = NULL, values = NULL) {
  s <- cm$source
  if (is.null(s)) stop("jaba: this model does not keep its source; build it again with cond_model()", call. = FALSE)
  for (v in names(data)) s$data[[v]] <- data[[v]]
  new <- if (is.function(model)) model(s$model) else model %||% s$model
  out <- cond_model(new, s$data, inits = inits %||% s$inits, strict = s$strict, cml = s$cml, coords = s$coords)
  for (v in intersect(names(values), out$est_vars)) {
    if (length(values[[v]]) == length(out$values[[v]])) out$values[[v]][] <- values[[v]]
  }
  out$values <- enforce_fixed(out, out$values)
  out
}

# 在 target 的宣告裡，把 term 加到參數 arg 上（NULL 時是第一個參數，例如 normal 的平均、bernoulli 的 logit），
# 並在它前面插入新的宣告 before（call 或 call 的 list）
add_term <- function(model, target, term, arg = NULL, before = list()) {
  st <- as.list(model$expr)
  k <- which(vapply(st, \(e) is.call(e) && identical(e[[1]], as.name("~")) && identical(e[[2]], as.name(target)), logical(1)))
  if (length(k) != 1) stop(sprintf("jaba: the model has no declaration of `%s`", target), call. = FALSE)
  # y ~ f(...) |> g()：管線把 f(...) 放在 g 的第一個參數
  put <- function(e) {
    if (is.call(e[[2]]) && as.character(e[[1]])[1] %in% dsl_modifiers) {
      e[[2]] <- put(e[[2]])
      return(e)
    }
    a <- arg %||% names(e)[2] %||% ""
    at <- if (nzchar(a)) which(names(e) == a) else 2L
    if (length(at) != 1) stop(sprintf("jaba: the declaration of `%s` has no argument `%s`", target, a), call. = FALSE)
    e[[at]] <- call("+", e[[at]], term)
    e
  }
  st[[k]][[3]] <- put(st[[k]][[3]])
  model$expr <- as.call(append(st, if (is.call(before)) list(before) else before, k - 1))
  model
}

# 模型與資料都沒有用到的名稱
fresh_name <- function(cm, base) {
  taken <- c(all.names(cm$source$model$expr), names(cm$source$data), names(cm$values))
  while (base %in% taken) base <- paste0(base, "_")
  base
}
