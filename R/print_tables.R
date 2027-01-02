# How tables and checks are printed: numbers to three decimals, at most 40 rows. Numbers in the object are not rounded.

p_columns <- c("p", "p.value", "p.holm", "Pr(>Chisq)")
small_columns <- c("worst", "limit", "tolerance")

# A table of results. title is printed above the table, note below it
as_cond_table <- function(x, title = NULL, note = NULL) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  structure(x, class = c("jaba_cond_table", "data.frame"), title = title, note = note)
}

# The text of one column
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

# The text of a table, one line per row. Numbers are right-aligned, text left-aligned. Row names that are text go into the
# first column
format_cond_table <- function(x, digits = 3, n = 40) {
  x <- as.data.frame(x)[order(names(x) != "par", names(x) != "label")]  # the labels print next to the names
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

# The most similar name for a typing error; NULL when none is similar enough. Case and punctuation do not count as a
# difference
closest_name <- function(name, choices) {
  if (length(choices) == 0) return(NULL)
  squash <- \(x) gsub("[^a-z0-9]", "", tolower(x))
  d <- drop(utils::adist(squash(name), squash(choices)))
  if (min(d) > max(1, round(nchar(name) / 3))) return(NULL)
  near <- which(d == min(d))
  choices[near[which.min(abs(nchar(choices[near]) - nchar(name)))]]
}

# A sentence to append to an error message: " Did you mean `theta`?", or "" when none is similar enough
did_you_mean <- function(name, choices) {
  near <- closest_name(name, choices)
  if (is.null(near)) "" else sprintf(" Did you mean `%s`?", near)
}
