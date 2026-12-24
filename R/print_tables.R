# 表格與檢查的印法：數字到小數三位，最多 40 列。物件裡的數字不四捨五入。

p_columns <- c("p", "p.value", "p_value", "p_holm", "p.holm", "Pr(>Chisq)")
small_columns <- c("worst", "limit", "tolerance")

# 結果表。title 印在表的上面，note 印在下面
as_cond_table <- function(x, title = NULL, note = NULL) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  structure(x, class = c("jaba_cond_table", "data.frame"), title = title, note = note)
}

# 檢查的結果：一列一項檢查。欄自由，慣用 check、worst、limit、passed、detail。
# attr(x, "passed") 是全部通過與否，預設看 passed 這一欄
as_cond_check <- function(x, passed = NULL, title = NULL, note = NULL) {
  x <- as_cond_table(x, title, note)
  class(x) <- c("jaba_cond_check", class(x))
  attr(x, "passed") <- passed %||% check_passed(x)
  x
}

# NA（沒有做的檢查）不算失敗
check_passed <- function(x) {
  if (is.null(x[["passed"]])) attr(x, "passed") else all(x[["passed"]] %in% c(TRUE, NA))
}

# 一欄的文字
format_column <- function(x, name = "", digits = 3) {
  if (!is.numeric(x)) return(ifelse(is.na(x), "", as.character(x)))
  limit <- 10^-digits
  out <- if (name %in% p_columns) {
    ifelse(x < limit, paste0("<", formatC(limit, format = "f", digits = digits)), formatC(x, format = "f", digits = digits))
  } else if (name %in% small_columns) {
    formatC(x, format = "g", digits = digits)
  } else if (is.integer(x)) {
    formatC(x, format = "d")
  } else {
    huge <- is.finite(x) & abs(x) >= 1e10
    ifelse(huge, formatC(x, format = "e", digits = digits), formatC(x, format = "f", digits = digits))
  }
  out[is.na(x)] <- ""
  out
}

# 表的文字，一列一行。數字靠右，文字靠左。列名是文字時放在第一欄
format_cond_table <- function(x, digits = 3, n = 40) {
  rows <- attr(x, "row.names")
  shown <- seq_len(min(nrow(x), n))
  cols <- lapply(seq_along(x), \(j) format_column(x[[j]][shown], names(x)[j], digits))
  left <- !vapply(seq_along(x), \(j) is.numeric(x[[j]]), TRUE)
  head <- names(x)
  if (is.character(rows) && !identical(rows, as.character(seq_along(rows)))) {
    cols <- c(list(rows[shown]), cols)
    left <- c(TRUE, left)
    head <- c("", head)
  }
  if (length(cols) == 0) return(character())
  cells <- rbind(head, matrix(unlist(cols), length(shown), length(cols)))
  width <- apply(cells, 2, \(s) max(nchar(s)))
  cells <- vapply(seq_along(width), \(j) formatC(cells[, j], width = if (left[j]) -width[j] else width[j]), character(nrow(cells)))
  lines <- apply(matrix(cells, ncol = length(width)), 1, paste, collapse = "  ")
  c(sub("\\s+$", "", lines), if (nrow(x) > length(shown)) sprintf("... %d more rows, print(x, n = Inf) shows them", nrow(x) - length(shown)))
}

#' Printing of tables and checks
#'
#' Tables and checks of jaba are data frames. They print with 3 decimals and at
#' most 40 rows; the values keep full precision (`x$estimate`,
#' `as.data.frame(x)`). A p-value below 0.001 prints as `<0.001`.
#' For a check, `attr(x, "passed")` is `TRUE` when every row passed.
#'
#' @param x A table or a check.
#' @param digits Decimals.
#' @param n Largest number of rows to print; `Inf` for all.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @name jaba-tables
NULL

#' @rdname jaba-tables
#' @export
print.jaba_cond_table <- function(x, digits = 3, n = 40, ...) {
  if (!is.null(attr(x, "title"))) cat(attr(x, "title"), "\n", sep = "")
  cat(format_cond_table(x, digits, n), sep = "\n")
  if (!is.null(attr(x, "note"))) cat(attr(x, "note"), sep = "\n")
  invisible(x)
}

#' @rdname jaba-tables
#' @export
print.jaba_cond_check <- function(x, digits = 3, n = 40, ...) {
  NextMethod()
  passed <- check_passed(x)
  bad <- if (!is.null(x[["passed"]])) which(x[["passed"]] %in% FALSE)
  what <- if (!is.null(x[["check"]])) x[["check"]][bad] else as.character(bad)
  if (isTRUE(passed)) {
    cat("All checks passed\n")
  } else if (isFALSE(passed)) {
    cat("Failed", if (length(bad) > 0) paste0(": ", paste(utils::head(what, 8), collapse = ", "), if (length(bad) > 8) ", ..."), "\n", sep = "")
  }
  invisible(x)
}

# 打錯字時最像的名字，沒有夠像的回傳 NULL。大小寫與標點不算差別
closest_name <- function(name, choices) {
  if (length(choices) == 0) return(NULL)
  squash <- \(x) gsub("[^a-z0-9]", "", tolower(x))
  d <- drop(utils::adist(squash(name), squash(choices)))
  if (min(d) > max(1, round(nchar(name) / 3))) return(NULL)
  near <- which(d == min(d))
  choices[near[which.min(abs(nchar(choices[near]) - nchar(name)))]]
}

# 接在錯誤訊息後面的一句話：" Did you mean `theta`?"，沒有夠像的是 ""
did_you_mean <- function(name, choices) {
  near <- closest_name(name, choices)
  if (is.null(near)) "" else sprintf(" Did you mean `%s`?", near)
}
