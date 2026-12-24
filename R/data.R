# 測驗資料：反應、作答時間、共變數，一個表換成 cond_model() 要的長格式 list。
#
# 寬格式一人一列，長格式一人一題一列；兩種進來，出去的 list 相同（先照題目、再照人排）。
# 反應與時間各有自己的索引（person、item 與 person_t、item_t），缺的格子不必是同一格。

#' Data of a test for cond_model()
#'
#' Takes the responses, the response times and the covariates of persons, checks
#' them, and returns the list that [cond_model()] needs: one element per observed
#' response and per observed time, with index vectors.
#'
#' Data come in one of two shapes. Both give the same list.
#' * Wide: one row per person, one column per item. `resp` and `time` are
#'   matrices, data frames, or the names of columns of `data`.
#' * Long: one row per person and item. Give `person` and `item` as well.
#'   `resp`, `time`, `person` and `item` are vectors or names of columns of
#'   `data`.
#'
#' Responses are coded 0/1 (`TRUE` and `FALSE` are accepted). Covariates must be
#' numeric. Centre them: the latent regressions of [rt_model()] have no
#' intercept.
#'
#' @section Missing values:
#' A cell without a response or without a time is left out, with a message that
#' gives the count. A response may be missing where the time is there, and the
#' other way round. Persons without any response or time are left out as well.
#' Missing covariates stop: drop those persons first.
#'
#' @section Units of time:
#' Use seconds. The unit only shifts the time intensities `lambda`: with
#' milliseconds each of them is larger by log(1000) = 6.91. The default prior of
#' `lambda` in [rt_priors()] is meant for seconds.
#'
#' @param resp Responses, coded 0/1.
#' @param time Response times in seconds.
#' @param log_time Log response times, instead of `time`.
#' @param cov Covariates of the persons: names of columns of `data`, or a matrix
#'   or data frame with one row per person (wide) or per row of the data (long).
#' @param id Labels of the persons in wide data, a vector or the name of a column
#'   of `data`. The default is the row names of `resp`, or 1 to N.
#' @param data A data frame that holds the columns.
#' @param person,item For long data: who answered which item.
#' @return A list of class `jaba_cond_data`: `y`, `person`, `item`; with times
#'   `lt` (log time), `person_t`, `item_t`, `lt_mean` and `lt_sd` (mean and
#'   standard deviation of `lt`); `N`, `J`; every covariate under its own name, a
#'   vector of length `N`, and all of them as the matrix `X`. The attributes `id`
#'   and `items` are the labels, `coords` holds them for [cond_model()], so the
#'   results print `b[item01]`, and `dim = "item"` works in a model.
#' @examples
#' set.seed(1)
#' wide <- data.frame(id = sprintf("P%02d", 1:40), q1 = rbinom(40, 1, 0.6), q2 = rbinom(40, 1, 0.4),
#'   t1 = rlnorm(40, 3, 0.4), t2 = rlnorm(40, 3, 0.4), age = rnorm(40))
#' d <- cond_data(c("q1", "q2"), time = c("t1", "t2"), cov = "age", id = "id", data = wide)
#' d
#' str(d$y)
#'
#' # the same data in long format
#' long <- data.frame(id = rep(wide$id, 2), task = rep(c("q1", "q2"), each = 40),
#'   correct = c(wide$q1, wide$q2), rt = c(wide$t1, wide$t2), age = rep(wide$age, 2))
#' d2 <- cond_data("correct", time = "rt", cov = "age", person = "id", item = "task", data = long)
#' all.equal(d, d2)
#' @export
cond_data <- function(resp, time = NULL, log_time = NULL, cov = NULL, id = NULL, data = NULL, person = NULL, item = NULL) {
  if (!is.null(data) && !is.data.frame(data)) stop("jaba: `data` must be a data frame", call. = FALSE)
  if (!is.null(time) && !is.null(log_time)) stop("jaba: give either `time` (seconds) or `log_time`, not both", call. = FALSE)
  if (is.null(person) != is.null(item)) stop("jaba: long data need both `person` and `item`", call. = FALSE)
  x <- if (is.null(person)) read_wide(resp, time, log_time, cov, id, data) else {
    if (!is.null(id)) stop("jaba: `id` is for wide data; long data have `person`", call. = FALSE)
    read_long(resp, time, log_time, cov, data, person, item)
  }
  check_resp(x$Y, x$items)
  if (!is.null(x$L)) check_times(x$L, x$items, seconds = is.null(log_time))
  X <- check_cov(x$X)
  # 什麼都沒有答的人
  empty <- rowSums(!is.na(x$Y)) + (if (is.null(x$L)) 0 else rowSums(!is.na(x$L))) == 0
  note_missing(x$Y, x$L, empty)
  keep <- !empty
  as_cond_data(x$Y[keep, , drop = FALSE], x$L[keep, , drop = FALSE], X[keep, , drop = FALSE], x$id[keep], x$items)
}

# 人 × 題的矩陣換成 list
as_cond_data <- function(Y, L, X, id, items) {
  N <- nrow(Y)
  J <- ncol(Y)
  # 人的標籤：1..N 或重複的 id 用編號
  labels <- as.character(id)
  numbered <- anyDuplicated(labels) > 0 || identical(labels, as.character(seq_len(N)))
  if (numbered) labels <- as.character(seq_len(N))
  index <- function(M) {
    cell <- which(!is.na(M))
    p <- (cell - 1L) %% N + 1L
    list(cell = cell, person = if (numbered) p else structure(p, levels = labels, class = "factor"),
      item = structure((cell - 1L) %/% N + 1L, levels = items, class = "factor"))
  }
  i <- index(Y)
  out <- list(y = as.integer(Y[i$cell]), person = i$person, item = i$item)
  if (!is.null(L)) {
    i <- index(L)
    lt <- as.numeric(L[i$cell])
    out <- c(out, list(lt = lt, person_t = i$person, item_t = i$item, lt_mean = mean(lt), lt_sd = stats::sd(lt)))
  }
  out <- c(out, list(N = N, J = J))
  coords <- list(person = labels, item = items)
  if (!is.null(X)) {
    clash <- intersect(colnames(X), c(names(out), "X"))
    if (length(clash) > 0) {
      stop(sprintf("jaba: the covariate `%s` has the name of another part of the data (%s). Rename that column", clash[1],
        paste(names(out), collapse = ", ")), call. = FALSE)
    }
    dimnames(X) <- list(NULL, colnames(X))
    out <- c(out, lapply(stats::setNames(seq_len(ncol(X)), colnames(X)), \(k) as.numeric(X[, k])), list(X = X))
    coords$cov <- colnames(X)
  }
  structure(out, class = "jaba_cond_data", id = unname(id), items = items, coords = coords)
}

# ---- 讀進來 ------------------------------------------------------------------------

# data 的幾欄，或矩陣、資料框。文字的反應要先改成 0/1，訊息照看到的值寫
read_block <- function(x, data, what, hint = NULL) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && is.null(dim(x))) {
    if (is.null(data)) stop(sprintf("jaba: `%s` is given as column names; pass the data frame as `data =`", what), call. = FALSE)
    lost <- setdiff(x, names(data))
    if (length(lost) > 0) {
      stop(sprintf("jaba: `%s`: columns not in `data`: %s.%s", what, paste(lost, collapse = ", "), did_you_mean(lost[1], names(data))),
        call. = FALSE)
    }
    x <- data[x]
  }
  if (is.factor(x)) x <- data.frame(x = x)
  if (is.data.frame(x)) {
    ok <- vapply(x, \(v) is.numeric(v) || is.logical(v), TRUE)
    if (!all(ok)) {
      stop(sprintf("jaba: `%s`: non-numeric columns: %s%s", what, paste(names(x)[!ok], collapse = ", "),
        if (is.null(hint)) "" else hint(x[!ok])), call. = FALSE)
    }
  } else if (!is.numeric(x) && !is.logical(x)) {
    stop(sprintf("jaba: `%s` must be numeric%s", what, if (is.null(hint)) "" else hint(list(as.vector(x)))), call. = FALSE)
  }
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  x
}

recode_hint <- function(block) {
  v <- unique(unlist(lapply(block, \(x) as.character(unique(x)))))
  v <- v[!is.na(v)]
  if (length(v) == 0) return("")
  right <- v[grepl("^(correct|right|true|yes|1|c)$", tolower(v))]
  sprintf(" (values: %s%s). Recode them to 0/1 first, for example data[resp] <- lapply(data[resp], function(x) as.integer(x == \"%s\"))",
    paste0("\"", utils::head(v, 4), "\"", collapse = ", "), if (length(v) > 4) ", ..." else "", c(right, v)[1])
}

dummy_hint <- function(block) {
  paste0(". Covariates must be numeric. Dummy-code a categorical one first, for example model.matrix(~ grade, data)[, -1] ",
    "(k - 1 columns for k categories) or data$female <- as.numeric(data$gender == \"F\"), then centre it")
}

item_labels <- function(J) sprintf("item%0*d", max(2, nchar(J)), seq_len(J))

to_log <- function(time, log_time, data) {
  if (!is.null(log_time)) return(read_block(log_time, data, "log_time"))
  T <- read_block(time, data, "time")
  if (is.null(T)) return(NULL)
  bad <- T[!is.na(T) & T <= 0]
  if (length(bad) > 0) {
    stop("jaba: `time` must be positive seconds. ",
      if (any(bad < 0)) "Negative values look like log times: use `log_time =`" else
        "If 0 stands for a missing time, set those cells to NA first", call. = FALSE)
  }
  log(T)
}

read_wide <- function(resp, time, log_time, cov, id, data) {
  Y <- read_block(resp, data, "resp", recode_hint)
  L <- to_log(time, log_time, data)
  what <- if (is.null(log_time)) "time" else "log_time"
  if (!is.null(L) && !identical(dim(L), dim(Y))) {
    stop(sprintf("jaba: `%s` is %d x %d but `resp` is %d x %d", what, nrow(L), ncol(L), nrow(Y), ncol(Y)), call. = FALSE)
  }
  if (is.character(id) && length(id) == 1 && !is.null(data)) {
    if (!id %in% names(data)) stop(sprintf("jaba: the `id` column `%s` is not in `data`.%s", id, did_you_mean(id, names(data))), call. = FALSE)
    who <- data[[id]]
  } else {
    # 資料框的自動列名不是 id
    auto <- is.data.frame(data) || (is.data.frame(resp) && is.integer(attr(resp, "row.names")))
    who <- id %||% (if (!auto) rownames(Y)) %||% seq_len(nrow(Y))
  }
  if (is.factor(who)) who <- as.character(who)
  if (length(who) != nrow(Y)) stop(sprintf("jaba: `id` has length %d; `resp` has %d persons", length(who), nrow(Y)), call. = FALSE)
  if (anyNA(who)) stop(sprintf("jaba: `id` has %d missing values", sum(is.na(who))), call. = FALSE)
  check_wide(Y, who, list(resp = resp, time = time %||% log_time, id = id), data)
  X <- read_block(cov, data, "cov", dummy_hint)
  if (!is.null(X) && nrow(X) != nrow(Y)) {
    stop(sprintf("jaba: `cov` has %d rows; `resp` has %d persons", nrow(X), nrow(Y)), call. = FALSE)
  }
  items <- colnames(Y) %||% item_labels(ncol(Y))
  if (anyDuplicated(items)) stop(sprintf("jaba: two columns of `resp` are named %s", items[duplicated(items)][1]), call. = FALSE)
  list(Y = unname(Y), L = if (!is.null(L)) unname(L), X = X, id = who, items = items)
}

read_long <- function(resp, time, log_time, cov, data, person, item) {
  one <- function(x, what, hint = NULL) {
    # 一欄只有一個名稱；更長的文字向量是反應本身
    if (is.character(x) && length(x) > 1) x <- factor(x)
    x <- read_block(x, data, what, hint)
    if (!is.null(x) && ncol(x) != 1) {
      stop(sprintf("jaba: with `person` and `item` the data are long, so `%s` is one column; it has %d", what, ncol(x)), call. = FALSE)
    }
    x
  }
  y <- one(resp, "resp", recode_hint)
  key <- function(x, what) {
    if (is.character(x) && length(x) == 1 && !is.null(data)) {
      if (!x %in% names(data)) stop(sprintf("jaba: `%s`: column `%s` is not in `data`.%s", what, x, did_you_mean(x, names(data))), call. = FALSE)
      x <- data[[x]]
    }
    if (length(x) != nrow(y)) stop(sprintf("jaba: `%s` has length %d; `resp` has %d rows", what, length(x), nrow(y)), call. = FALSE)
    if (anyNA(x)) stop(sprintf("jaba: `%s` has %d missing values", what, sum(is.na(x))), call. = FALSE)
    x
  }
  p <- key(person, "person")
  i <- key(item, "item")
  # 順序：factor 照水準，數字由小到大，文字照出現的先後
  order_of <- \(x) if (is.factor(x)) levels(droplevels(x)) else if (is.numeric(x)) sort(unique(x)) else unique(x)
  who <- order_of(p)
  items <- order_of(i)
  p <- match(as.character(p), as.character(who))
  i <- match(as.character(i), as.character(items))
  cell <- (i - 1) * length(who) + p
  if (anyDuplicated(cell)) {
    k <- which(duplicated(cell))
    stop(sprintf("jaba: %d rows repeat a person and an item (first: person %s, item %s, row %d); keep one row for each", length(k),
      who[p[k[1]]], items[i[k[1]]], k[1]), call. = FALSE)
  }
  fill <- function(x) {
    if (is.null(x)) return(NULL)
    M <- matrix(NA_real_, length(who), length(items))
    M[cell] <- x
    M
  }
  what <- if (is.null(log_time)) "time" else "log_time"
  L <- one(to_log(time, log_time, data), what)
  if (!is.null(L) && nrow(L) != nrow(y)) stop(sprintf("jaba: `%s` has %d rows; `resp` has %d", what, nrow(L), nrow(y)), call. = FALSE)
  X <- read_block(cov, data, "cov", dummy_hint)
  if (!is.null(X)) {
    if (nrow(X) != nrow(y)) stop(sprintf("jaba: `cov` has %d rows; `resp` has %d", nrow(X), nrow(y)), call. = FALSE)
    first <- match(seq_along(who), p)
    same <- X == X[first[p], , drop = FALSE] | (is.na(X) & is.na(X[first[p], , drop = FALSE]))
    vary <- which(colSums(!same | is.na(same)) > 0)
    if (length(vary) > 0) {
      stop(sprintf("jaba: the covariate %s changes within a person; a covariate of cond_data() has one value per person",
        colnames(X)[vary[1]] %||% vary[1]), call. = FALSE)
    }
    X <- X[first, , drop = FALSE]
  }
  list(Y = fill(y), L = fill(L), X = X, id = if (is.factor(who)) as.character(who) else who, items = as.character(items))
}

# ---- 檢查 --------------------------------------------------------------------------

check_resp <- function(Y, items) {
  v <- sort(unique(as.vector(Y)))
  if (length(v) == 0) stop("jaba: `resp` has no observed response", call. = FALSE)
  if (!all(v %in% c(0, 1))) {
    if (length(v) == 2) stop(sprintf("jaba: `resp` is coded %s/%s; recode it to 0/1, for example %s", v[1], v[2],
      if (v[2] - v[1] == 1) sprintf("resp - %s", v[1]) else sprintf("(resp - %s) / %s", v[1], v[2] - v[1])), call. = FALSE)
    stop(sprintf("jaba: `resp` must be 0/1 (values found: %s%s). For ordered categories write the model with ordered_logistic() or partial_credit()",
      paste(utils::head(v, 6), collapse = ", "), if (length(v) > 6) ", ..." else ""), call. = FALSE)
  }
  n <- colSums(!is.na(Y))
  one <- which(colSums(Y, na.rm = TRUE) %in% 0 & n > 0 | colSums(Y, na.rm = TRUE) == n)
  if (length(one) > 0) {
    said <- ifelse(n[one] == 0, "no response", colSums(Y, na.rm = TRUE)[one] / pmax(n[one], 1))
    stop(sprintf("jaba: items without variation (everyone answers the same): %s. Their parameters are not identified; drop them",
      paste(sprintf("%s = %s", items[one], said), collapse = ", ")), call. = FALSE)
  }
}

# 單位弄錯是最常見的：毫秒、把 log 時間當秒、把秒當 log 時間
check_times <- function(L, items, seconds) {
  l <- L[!is.na(L)]
  if (length(l) == 0) stop("jaba: there is no observed time", call. = FALSE)
  if (any(!is.finite(l))) stop("jaba: the times must be finite", call. = FALSE)
  m <- stats::median(l)
  if (seconds) {
    if (exp(m) > 1000) {
      warning(sprintf(paste0("jaba: `time` has median %.0f. If these are milliseconds, divide them by 1000. The unit shifts only the ",
        "time intensities (lambda, by log(1000) = 6.91), but the default prior of lambda is meant for seconds"), exp(m)), call. = FALSE)
    }
    if (exp(max(l)) < 15 && exp(m) < 6) {
      warning(sprintf("jaba: `time` lies in (%.2f, %.2f) with median %.2f. If these are already log times, pass them as `log_time =`",
        exp(min(l)), exp(max(l)), exp(m)), call. = FALSE)
    }
  } else if (min(l) > 0 && m > 15) {
    warning(sprintf("jaba: `log_time` has median %.1f. These look like raw seconds; pass them as `time =`", m), call. = FALSE)
  }
  flat <- which(apply(L, 2, \(v) sum(!is.na(v)) > 1 && stats::sd(v, na.rm = TRUE) < 1e-8))
  if (length(flat) > 0) {
    warning(sprintf("jaba: times without variation (everyone the same time): %s. Their residual variance goes to 0; check the data",
      paste(items[flat], collapse = ", ")), call. = FALSE)
  }
}

check_cov <- function(X) {
  if (is.null(X)) return(NULL)
  if (anyNA(X)) {
    stop(sprintf("jaba: `cov` has %d missing values in %d persons. Drop those persons first, for example data[stats::complete.cases(data[cov]), ]",
      sum(is.na(X)), sum(rowSums(is.na(X)) > 0)), call. = FALSE)
  }
  if (is.null(colnames(X))) colnames(X) <- sprintf("x%d", seq_len(ncol(X)))
  odd <- colnames(X) != make.names(colnames(X), unique = TRUE)
  if (any(odd)) {
    stop(sprintf("jaba: the covariate name `%s` cannot be used in a model; rename it, for example `%s`", colnames(X)[odd][1],
      make.names(colnames(X)[odd][1])), call. = FALSE)
  }
  m <- colMeans(X)
  off <- abs(m) > 0.5 * pmax(apply(X, 2, stats::sd), 1e-8)
  if (any(off)) {
    warning(sprintf(paste0("jaba: covariates not centred (%s). The latent regressions of rt_model() have no intercept: centre or ",
      "standardize them, or use rt_model(intercept = TRUE)"), paste(sprintf("%s mean %.2f", names(m)[off], m[off]), collapse = ", ")), call. = FALSE)
  }
  X
}

note_missing <- function(Y, L, empty) {
  gone <- c(if (anyNA(Y)) sprintf("%d missing responses", sum(is.na(Y))), if (anyNA(L)) sprintf("%d missing times", sum(is.na(L))))
  if (length(gone) == 0) return(invisible())
  message(sprintf("jaba: left out %s%s", paste(gone, collapse = " and "),
    if (any(empty)) sprintf(", and %d persons without any data", sum(empty)) else ""))
}

# 長格式當成寬格式給：只有一題，或 id 在大多數的列重複
check_wide <- function(Y, id, given, data) {
  n <- nrow(Y)
  again <- duplicated(id)
  n_id <- sum(!again)
  if (ncol(Y) == 1 || n_id <= n / 2) {
    name <- \(x, default) if (is.character(x) && length(x) == 1) x else default
    shape <- sprintf("%d item%s%s", ncol(Y), if (ncol(Y) > 1) "s" else "", if (any(again)) sprintf(", %d distinct ids on %d rows", n_id, n) else "")
    stop(sprintf(paste0("jaba: the data look like long format (%s). With one row per person and item, say which is which: ",
      "cond_data(resp = \"%s\",%s person = \"%s\", item = \"%s\", data = ...)"), shape, name(given$resp, "resp"),
      if (is.null(given$time)) "" else sprintf(" time = \"%s\",", name(given$time, "time")), name(given$id, "id"),
      long_item_column(given, data, id)), call. = FALSE)
  }
  if (any(again)) {
    warning(sprintf("jaba: `id` has %d repeated value%s (%s). Each person should be one row; the persons are numbered 1 to %d instead",
      sum(again), if (sum(again) > 1) "s" else "", paste(utils::head(unique(id[again]), 3), collapse = ", "), n), call. = FALSE)
  }
}

# data 裡看起來是題目的那一欄：不同的值和每人的列數一樣多
long_item_column <- function(given, data, id) {
  per <- max(table(id))
  if (is.null(data) || per < 2) return("item")
  left <- setdiff(names(data), unlist(Filter(is.character, given)))
  hit <- left[vapply(left, \(v) length(unique(data[[v]])) == per, TRUE)]
  if (length(hit) > 0) hit[1] else "item"
}

#' @rdname cond_data
#' @param x A result of `cond_data()`.
#' @param ... Not used.
#' @export
print.jaba_cond_data <- function(x, ...) {
  items <- attr(x, "items") %||% levels(x$item)
  size <- c(if (!is.null(x$y)) sprintf("%d responses", length(x$y)), if (!is.null(x$lt)) sprintf("%d response times", length(x$lt)))
  cat(sprintf("jaba data: %d persons x %d items, %s\n", x$N, x$J, if (length(size) == 0) "no responses yet" else paste(size, collapse = ", ")))
  if (length(items) > 0) cat("  items:", paste(c(utils::head(items, 6), if (length(items) > 6) "..."), collapse = ", "), "\n")
  if (!is.null(x$X)) cat("  covariates:", paste(colnames(x$X), collapse = ", "), "\n")
  cat("  names for a model:", paste(names(x), collapse = ", "), "\n")
  invisible(x)
}
