# Names of the elements: b[3], or b[item03] in a model with labels. coef(), summary(), the draws and the
# messages all use the names from here.
#
# The labels come from a factor or a character index in the data, or from cond_model(coords = ), and are stored
# in cm$labels: one list per variable, one entry per axis (NULL for an axis without labels).
# A matrix is written L[3,2], with labels L[item03,2]: an axis without labels uses numbers. The same as in the
# other engines (jaba.graph::graph_name_elements()).

# n is the number of elements. Numbers are used when cm is left out, or when n is not the length of that
# variable
elem_names <- function(v, n, cm = NULL) {
  if (n == 1) return(v)
  plain <- sprintf("%s[%d]", v, seq_len(n))
  labels <- cm$labels[[v]]
  x <- cm$values[[v]]
  dims <- dim(x) %||% length(x)
  if (length(x) != n || is.null(labels) && length(dims) < 2L) return(plain)
  has <- vapply(seq_along(dims), \(a) length(labels) >= a && length(labels[[a]]) == dims[a], logical(1))
  if (!any(has) && length(dims) < 2L) return(plain)
  axes <- lapply(seq_along(dims), \(a) if (has[a]) as.character(labels[[a]]) else as.character(seq_len(dims[a])))
  sprintf("%s[%s]", v, do.call(paste, c(expand.grid(axes, stringsAsFactors = FALSE), sep = ",")))
}

element_names <- function(var, x, cm = NULL) elem_names(var, length(x), cm)

# Names of a block: cond_plan() stores the names in b$labels. Numbers are used when n is not the number of
# elements (coordinates such as log ratios)
block_names <- function(b, n = b$n_elem) {
  if (length(b$labels) == n) b$labels else elem_names(b$var, n)
}

# The numbers of the persons, or their labels when there are any
unit_column <- function(cm, v, n) {
  labels <- cm$labels[[v]]
  if (length(labels) >= 1 && length(labels[[1]]) == n) as.character(labels[[1]]) else seq_len(n)
}
