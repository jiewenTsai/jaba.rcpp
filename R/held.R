# fix(): fixed elements --------------------------------------------------------------
#
# The rules are in jaba.graph (R/dsl_fix.R): fixed elements are constants and the prior has rows only for the
# free elements, so they are not data for the unknowns in the prior.
# fix(values, as_data = TRUE) adds an observed declaration `<name>_fixed`, and only then do the fixed values
# count. The expressions of jaba need "one variable, one value per element", so the statements of the constants
# are taken out of the code here:
# - a variable that is fixed as a whole becomes data of the same name (cm$constants)
# - a partly fixed variable keeps the prior of its free elements, the fixed values are recorded in cm$fixed (NA
#   is free), and enforce_fixed() keeps the original values
# - when multi_normal() fixes only a part of a row, jaba.graph splits it into several declarations by the
#   pattern of the free elements; here it is turned back into one dmnorm declaration, and the prior of each row
#   is the marginal distribution of the free elements (mvn_prior())

translate_held <- function(model, data, coords, strict) {
  translate <- \(m) withCallingHandlers(jaba.graph::dsl_translate(m, data, coords = coords, strict = strict), error = explain_fix)
  tr <- translate(model)
  held <- tr$held
  if (length(held) == 0) return(tr)
  if (length(tr$tie) > 0) return(tr)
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
    # Drop the rows that are fixed as a whole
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

# Two forms that jaba.graph does not accept: say how to write them in jaba
explain_fix <- function(e) {
  text <- conditionMessage(e)
  v <- sub("^[^`]*`([^`]*)`.*$", "\\1", text)
  if (grepl("cannot combine ordered() with fix()", text, fixed = TRUE)) {
    stop(sprintf(paste0("jaba: `%s` cannot have both ordered() and fix(). Leave ordered() out, set options(jaba.graph.strict = FALSE), ",
      "and give increasing starting values: start = list(%s = ...)"), v, v), call. = FALSE)
  }
  if (grepl("cannot combine integration", text, fixed = TRUE) && grepl("fix()", text, fixed = TRUE)) {
    stop(sprintf(paste0("jaba: `%s` is integrated out (quadrature(), laplace() or enumerate()), so fix(), tie(), ordered() and cut() cannot ",
      "hold it. For persons with a known value, leave the integration out and use gibbs()"), v), call. = FALSE)
  }
}

row_length <- function(x) {
  d <- dim(x) %||% length(x)
  d[length(d)]
}

# Keeps only the rows rows[i] of `for (i in 1:N) x[i, 1:K] ~ ...`
pick_rows <- function(s, rows, n) {
  i <- s[[2]]
  at <- call("[", as.name(rows), i)
  s[[4]] <- do.call(substitute, list(s[[4]], stats::setNames(list(at), as.character(i))))
  s[[3]] <- call(":", 1L, as.integer(n))
  s
}

# Whether multi_normal() has rows of which only a part is fixed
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

# Removes the fix() of vars from the text of the model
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

# ir_compile() needs the values of the elements without a prior row: the fixed values, and the starting values
# of the user for the other elements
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

# Observed declarations that the user can see: the copy of the fixed values from fix(as_data = TRUE) is not data
# of the user
is_held_copy <- function(cm, k) cm$ir$decls[[k]]$target %in% cm$held_data

held_copies <- function(cm) which(vapply(seq_along(cm$ir$decls), \(k) is_held_copy(cm, k), logical(1)))

# Messages name the original variable, not `<name>_fixed`
held_origin <- function(cm, targets) {
  copy <- vapply(cm$held, \(h) h$data_var %||% NA_character_, character(1))
  at <- match(targets, copy)
  unique(ifelse(is.na(at), targets, names(cm$held)[at]))
}

# Declaration numbers of the observed variables of the user
user_data_decls <- function(cm) {
  which(vapply(cm$ir$decls, \(d) identical(d$type, "stoch") && !d$target %in% c(cm$est_vars, cm$held_data), logical(1)))
}

# Variables fixed as a whole: names and values. In the engine they are data, but the user calls them by their
# original names
held_whole <- function(cm) {
  out <- lapply(cm$held, `[[`, "values")
  Filter(\(x) !anyNA(x), out)
}

# Unknowns that the user can name: those to be estimated, plus those fixed as a whole
named_vars <- function(cm) c(cm$est_vars, names(held_whole(cm)))

# Variables fixed as a whole in the tables: blocks without free parameters
held_blocks <- function(cm) {
  x <- held_whole(cm)
  lapply(stats::setNames(nm = names(x)), \(v) list(var = v, update = "held", n_elem = length(x[[v]]), free = rep(FALSE, length(x[[v]])),
    labels = if (!is.null(cm$labels[[v]])) elem_names(v, length(x[[v]]), cm)))
}

# One line printed for each estimation: whether the fixed elements count as data for the unknowns in the prior.
# The words are written by jaba.graph and are the same in the three engines
held_notes <- function(cm) unname(vapply(cm$held, `[[`, character(1), "note"))

say_held <- function(cm) {
  for (n in held_notes(cm)) message("jaba: ", n)
  invisible()
}

print_held <- function(cm) for (n in held_notes(cm)) cat("note: ", n, "\n", sep = "")
