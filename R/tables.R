# 結果表的另外兩種樣子：一題一列的寬表，與 knitr 文件裡的表。

#' Item tables and tables in a report
#'
#' `summary()` has one row per parameter. `as.data.frame(summary(fit), wide =
#' TRUE)` turns it into one row per item: a column for every variable with that
#' index, next to its standard error (`_se`) or posterior standard deviation
#' (`_sd`). A matrix such as `L[item01,2]` gives one column per second index
#' (`L.2`).
#'
#' In an R Markdown or Quarto document the tables, checks and equations of jaba
#' print as real tables and equations. That needs the knitr package.
#'
#' @param x A table, for example `summary(fit)`.
#' @param row.names,optional As in [as.data.frame()].
#' @param wide `TRUE` for one row per item.
#' @param by For the wide table: a variable that has the wanted index, when the
#'   model has several (items, groups). The default takes the index that most
#'   variables share. Variables with another index are left out, with a message.
#' @param ... Not used.
#' @return A plain data frame. The wide one has the column `index` first.
#' @examples
#' set.seed(1)
#' m <- rt_model("irt")
#' d <- cond_simulate(m, rt_design(N = 200, J = 4), at = list(a = 1, b = c(-1, 0, 0, 1)))
#' fit <- cond_ecm(cond_model(m, d))
#' as.data.frame(summary(fit), wide = TRUE)
#' @export
as.data.frame.jaba_cond_table <- function(x, row.names = NULL, optional = FALSE, ..., wide = FALSE, by = NULL) {
  class(x) <- "data.frame"
  attr(x, "title") <- attr(x, "note") <- attr(x, "passed") <- NULL
  if (!is.null(row.names)) attr(x, "row.names") <- row.names
  if (isTRUE(wide)) wide_table(x, by) else x
}

wide_table <- function(x, by = NULL) {
  value <- intersect(c("estimate", "mean"), names(x))[1]
  spread <- intersect(c("se", "sd"), names(x))[1]
  if (is.null(x$par) || is.na(value)) stop("jaba: wide = TRUE needs summary() of a fit (columns par and estimate or mean)", call. = FALSE)
  # a[item01]、L[item01,2]：變數、第一個索引、其餘的索引。標籤裡可以有逗號或括號，只在最後一個逗號切
  m <- regmatches(x$par, regexec("^([^[]+)\\[(.*)\\]$", x$par))
  has <- lengths(m) == 3
  if (!any(has)) stop("jaba: no parameter of the table has an index, so there is nothing to make wide", call. = FALSE)
  var <- index <- rest <- rep(NA_character_, length(m))
  var[has] <- vapply(m[has], `[`, "", 2)
  index[has] <- vapply(m[has], `[`, "", 3)
  for (v in unique(var[has])) {
    i <- which(var == v)
    two <- regmatches(index[i], regexec("^(.*),([^,]*)$", index[i]))
    if (!all(lengths(two) == 3)) next
    first <- vapply(two, `[`, "", 2)
    second <- vapply(two, `[`, "", 3)
    # 真的是矩陣：每個第一索引都配上同樣的第二索引
    if (length(i) != length(unique(first)) * length(unique(second))) next
    index[i] <- first
    rest[i] <- second
  }
  sets <- lapply(split(index[has], factor(var[has], unique(var[has]))), unique)
  if (is.null(by)) {
    same <- vapply(sets, \(s) sum(vapply(sets, identical, TRUE, s)), 0)
    by <- names(sets)[which.max(same)]
  } else if (!by %in% names(sets)) {
    stop(sprintf("jaba: `by = \"%s\"` is not an indexed variable of the table (%s)", by, paste(names(sets), collapse = ", ")), call. = FALSE)
  }
  take <- names(sets)[vapply(sets, setequal, TRUE, sets[[by]])]
  left <- setdiff(names(sets), take)
  if (length(left) > 0) {
    message(sprintf("jaba: left out of the wide table (another index): %s. by = \"%s\" shows it", paste(left, collapse = ", "), left[1]))
  }
  out <- data.frame(index = sets[[by]], stringsAsFactors = FALSE)
  for (v in take) for (r in unique(rest[which(var == v)])) {
    i <- which(var == v & (rest %in% r))
    i <- i[match(out$index, index[i])]
    name <- if (is.na(r)) v else paste0(v, ".", r)
    out[[name]] <- x[[value]][i]
    if (!is.na(spread)) out[[paste0(name, "_", spread)]] <- x[[spread]][i]
  }
  out
}

#' @exportS3Method knitr::knit_print
knit_print.jaba_cond_table <- function(x, digits = 3, n = 40, ...) {
  shown <- as.data.frame(x)[seq_len(min(nrow(x), n)), , drop = FALSE]
  text <- as.data.frame(lapply(seq_along(shown), \(j) format_column(shown[[j]], names(x)[j], digits)), col.names = names(x), check.names = FALSE,
    optional = TRUE)
  rows <- attr(x, "row.names")
  if (is.character(rows) && !identical(rows, as.character(seq_along(rows)))) text <- cbind(` ` = rows[seq_len(nrow(shown))], text)
  align <- ifelse(c(if (ncol(text) > ncol(x)) FALSE, vapply(as.list(shown), is.numeric, TRUE)), "r", "l")
  passed <- if (inherits(x, "jaba_cond_check")) check_passed(x)
  after <- c(attr(x, "note"), if (nrow(x) > n) sprintf("The first %d of %d rows.", n, nrow(x)),
    if (isTRUE(passed)) "All checks passed." else if (isFALSE(passed)) "Some checks failed.")
  out <- c(knitr::kable(text, format = "pipe", align = align, caption = attr(x, "title"), row.names = FALSE), "", after)
  knitr::asis_output(paste0("\n\n", paste(out, collapse = "\n"), "\n\n"))
}

#' @exportS3Method knitr::knit_print
knit_print.jaba_cond_equations <- function(x, ...) {
  if (identical(attr(x, "format"), "unicode")) {
    return(knitr::asis_output(paste0("\n\n```\n", paste(x, collapse = "\n"), "\n```\n\n")))
  }
  knitr::asis_output(paste0("\n\n$$\n", paste(x, collapse = "\n"), "\n$$\n\n"))
}
