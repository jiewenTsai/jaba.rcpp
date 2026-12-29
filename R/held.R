# fix()：固定的元素 ------------------------------------------------------------------
#
# 規則在 jaba.graph（R/dsl_fix.R）：固定的元素是常數，先驗只有自由元素的列，所以它們不是先驗裡未知數的資料。
# fix(values, as_data = TRUE) 多一個觀測宣告 `<名稱>_fixed`，固定值才算進去。
# jaba 的式子要讀到「一個變數、每個元素一個值」，所以這裡把常數的敘述從程式碼拿掉：
# - 整個固定的變數變成同名的資料（cm$constants）
# - 部分固定的變數留下自由元素的先驗，固定值記在 cm$fixed（NA 是自由的），enforce_fixed() 保持原值
# - multi_normal() 只固定一列的一部分時，jaba.graph 依自由元素的樣式拆成好幾個宣告；這裡換回一個 dmnorm 宣告，
#   每一列的先驗是自由元素的邊際分配（mvn_prior()）

translate_held <- function(model, data, coords, strict) {
  translate <- \(m) withCallingHandlers(jaba.graph::dsl_translate(m, data, coords = coords, strict = strict), error = explain_fix)
  tr <- translate(model)
  held <- tr$held
  if (length(held) == 0) return(tr)
  if (length(tr$tie) > 0 || length(tr$cut$vars) > 0) return(tr)
  all_fixed <- vapply(held, \(h) !anyNA(h$values), logical(1))
  tr$whole <- lapply(held[all_fixed], `[[`, "values")
  tr$fixed <- lapply(held[!all_fixed], `[[`, "values")
  part <- Filter(\(v) partly_fixed_rows(model, v, held[[v]]$values), names(tr$fixed))
  if (length(part) > 0) {
    out <- translate(drop_fix(model, part))
    out[c("held", "whole", "fixed")] <- tr[c("held", "whole", "fixed")]
    out$held[names(out$held) %in% part] <- held[part]
    tr <- out
  }
  tr$held_data <- unlist(lapply(held, `[[`, "data_var"))
  stmts <- as.list(tr$code)[-1]
  constant <- vapply(stmts, \(s) {
    u <- unloop(s)$stmt
    identical(u[[1]], as.name("<-")) && lhs_name(u[[2]]) %in% names(held)
  }, logical(1))
  stmts <- stmts[!constant]
  for (v in part) {
    # 整列固定的不要
    free <- matrix(is.na(held[[v]]$values), ncol = row_length(held[[v]]$values))
    rows <- which(rowSums(free) > 0)
    if (length(rows) == nrow(free)) next
    k <- which(vapply(stmts, \(s) lhs_name(unloop(s)$stmt[[2]]) == v, logical(1)))
    nm <- make.unique(c(names(data), names(tr$constants), all.names(tr$code), paste0(v, "_rows")))
    nm <- nm[length(nm)]
    tr$constants[[nm]] <- as.integer(rows)
    stmts[[k]] <- pick_rows(stmts[[k]], nm, length(rows))
  }
  tr$code <- as.call(c(as.name("{"), stmts))
  tr$constants[names(tr$whole)] <- tr$whole
  tr
}

# jaba.graph 不收的兩種寫法：說在 jaba 裡要怎麼寫
explain_fix <- function(e) {
  text <- conditionMessage(e)
  v <- sub("^[^`]*`([^`]*)`.*$", "\\1", text)
  if (grepl("cannot combine ordered() with fix()", text, fixed = TRUE)) {
    stop(sprintf(paste0("jaba: `%s` cannot have both ordered() and fix(). Leave ordered() out, and give increasing starting values: ",
      "cond_model(model, data, inits = list(%s = ...), strict = FALSE)"), v, v), call. = FALSE)
  }
  if (grepl("cannot combine integration", text, fixed = TRUE) && grepl("fix()", text, fixed = TRUE)) {
    stop(sprintf(paste0("jaba: `%s` is integrated out (quadrature(), laplace() or enumerate()), so fix(), tie(), ordered() and cut() cannot ",
      "hold it. For persons with a known value, leave the integration out and use cond_gibbs()"), v), call. = FALSE)
  }
}

row_length <- function(x) {
  d <- dim(x) %||% length(x)
  d[length(d)]
}

# `for (i in 1:N) x[i, 1:K] ~ ...` 只留第 rows[i] 列
pick_rows <- function(s, rows, n) {
  i <- s[[2]]
  at <- call("[", as.name(rows), i)
  s[[4]] <- do.call(substitute, list(s[[4]], stats::setNames(list(at), as.character(i))))
  s[[3]] <- call(":", 1L, as.integer(n))
  s
}

# multi_normal() 有沒有只固定一部分的列
partly_fixed_rows <- function(model, v, values) {
  dist <- unlist(lapply(model_statements(model), \(s) {
    if (length(s) == 3 && identical(s[[1]], as.name("~")) && identical(lhs_name(s[[2]]), v)) {
      e <- peel_statement(s[[3]])$call
      if (is.call(e)) as.character(e[[1]])[1]
    }
  }))
  if (!identical(dist, "multi_normal")) return(FALSE)
  n <- rowSums(matrix(is.na(values), ncol = row_length(values)))
  any(n > 0 & n < row_length(values))
}

# 模型文字裡把 vars 的 fix() 拿掉
drop_fix <- function(model, vars) {
  peel <- function(e) {
    if (!is.call(e) || !is.name(e[[1]]) || !as.character(e[[1]]) %in% pipe_verbs) return(e)
    if (identical(e[[1]], as.name("fix"))) return(peel(e[[2]]))
    e[[2]] <- peel(e[[2]])
    e
  }
  walk <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("~")) && length(e) == 3 && lhs_name(e[[2]]) %in% vars) {
      e[[3]] <- peel(e[[3]])
      return(e)
    }
    if (is.name(e[[1]]) && as.character(e[[1]]) %in% c("{", "for")) for (i in seq_along(e)[-1]) e[[i]] <- walk(e[[i]])
    e
  }
  model$expr <- walk(model$expr)
  model
}

# ir_compile() 要知道沒有先驗列的元素的值：固定值，其他元素照使用者的起始值
held_inits <- function(fixed, inits) {
  for (v in names(fixed)) {
    x <- fixed[[v]]
    own <- inits[[v]]
    free <- is.na(x)
    x[free] <- if (length(own) == length(x)) as.numeric(own)[free] else 0
    inits[[v]] <- x
  }
  inits
}

# 使用者看得到的觀測宣告：fix(as_data = TRUE) 的那份固定值不是使用者的資料
is_held_copy <- function(cm, k) cm$ir$decls[[k]]$target %in% cm$held_data

held_copies <- function(cm) which(vapply(seq_along(cm$ir$decls), \(k) is_held_copy(cm, k), logical(1)))

# 訊息裡說原來的變數，不說 `<名稱>_fixed`
held_origin <- function(cm, targets) {
  copy <- vapply(cm$held, \(h) h$data_var %||% NA_character_, character(1))
  at <- match(targets, copy)
  unique(ifelse(is.na(at), targets, names(cm$held)[at]))
}

# 使用者的觀測變數的宣告編號
user_data_decls <- function(cm) {
  which(vapply(cm$ir$decls, \(d) identical(d$type, "stoch") && !d$target %in% c(cm$est_vars, cm$held_data), logical(1)))
}

# 整個固定的變數：名稱與值。它們在引擎裡是資料，但是使用者照原來的名稱叫它
held_whole <- function(cm) {
  out <- lapply(cm$held, `[[`, "values")
  Filter(\(x) !anyNA(x), out)
}

# 使用者可以叫的未知數：要估計的，加上整個固定的
named_vars <- function(cm) c(cm$est_vars, names(held_whole(cm)))

# 表格裡的整個固定的變數：沒有自由參數的區塊
held_blocks <- function(cm) {
  x <- held_whole(cm)
  lapply(stats::setNames(nm = names(x)), \(v) list(var = v, update = "held", n_elem = length(x[[v]]), free = rep(FALSE, length(x[[v]])),
    labels = if (!is.null(cm$labels[[v]])) elem_names(v, length(x[[v]]), cm)))
}

# 每次估計印一行：固定的元素算不算先驗裡未知數的資料。字是 jaba.graph 寫好的，三個引擎相同
held_notes <- function(cm) unname(vapply(cm$held, `[[`, character(1), "note"))

say_held <- function(cm) {
  if (!isTRUE(held_state$quiet)) for (n in held_notes(cm)) message("jaba: ", n)
  invisible()
}

# 一次跑很多個擬合時只印第一次
held_state <- new.env(parent = emptyenv())

quiet_held <- function(expr, quiet = TRUE) {
  old <- held_state$quiet
  on.exit(held_state$quiet <- old)
  if (quiet) held_state$quiet <- TRUE
  expr
}

print_held <- function(cm) for (n in held_notes(cm)) cat("note: ", n, "\n", sep = "")
