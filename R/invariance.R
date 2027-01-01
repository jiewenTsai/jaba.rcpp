# Proving from the expressions that a group move does not change the likelihood --------------
#
# When theta and b are shifted together by D, a[item] * (theta[person] - b[item]) does not change. Here the
# expression is expanded into a polynomial and compared term by term before and after the move: a shift replaces
# theta[person] by theta[person] + D, a scaling replaces it by theta[person] * S. D and S are symbols, no
# numbers are put in, so what is proved holds for all parameter values. Functions that cannot be expanded
# (exp(), ilogit(), pmax()) require that each argument itself does not change.
#
# If there is no proof, the move is not done.
#
# Polynomial: a list in which each term is list(k = coefficient, p = exponents); the names of p are the names of
# the quantities (theta[person[i]], with D and S written as <D> and <S>)

poly_max <- 400L

cannot_prove <- function() stop(structure(class = c("jaba_cannot_prove", "error", "condition"), list(message = "not a polynomial", call = NULL)))

poly_num <- function(x) if (x == 0) list() else list(list(k = x, p = numeric()))
poly_atom <- function(key, power = 1) list(list(k = 1, p = stats::setNames(power, key)))

# Collects equal terms. When coefficients cancel, the rounding error is taken as 0
poly_tidy <- function(x) {
  if (length(x) > poly_max) cannot_prove()
  if (length(x) < 2) return(x)
  key <- vapply(x, \(m) paste(names(m$p), m$p, sep = "\r", collapse = "\n"), "")
  lapply(Filter(Negate(is.null), lapply(split(x, factor(key, unique(key))), \(g) {
    k <- vapply(g, `[[`, 0, "k")
    if (abs(sum(k)) <= 1e-12 * sum(abs(k))) NULL else list(k = sum(k), p = g[[1]]$p)
  })), identity)
}

poly_add <- function(a, b, sign = 1) poly_tidy(c(a, lapply(b, \(m) list(k = sign * m$k, p = m$p))))

poly_times <- function(a, b) {
  if (length(a) * length(b) > poly_max) cannot_prove()
  poly_tidy(unlist(lapply(a, \(x) lapply(b, \(y) {
    p <- c(x$p, y$p)
    p <- if (length(p) > 0) vapply(split(p, names(p)), sum, 0) else numeric()
    p <- p[p != 0]
    list(k = x$k * y$k, p = if (length(p) > 1) p[order(names(p))] else p)
  })), recursive = FALSE))
}

poly_same <- function(a, b) length(poly_add(a, b, -1)) == 0

# Name of a quantity. For a variable with only one value, k and k[1] are the same
atom_key <- function(cm, e) {
  v <- if (is.name(e)) e else if (call_name(e) == "[" && is.name(e[[2L]])) e[[2L]]
  if (!is.null(v) && length(cm$values[[as.character(v)]]) == 1L) return(as.character(v))
  paste(deparse(e, width.cutoff = 500L), collapse = " ")
}

# Polynomial of an expression. When move is NULL it is the original one, otherwise the one after the move
expr_poly <- function(cm, e, move = NULL, moved = character()) {
  self <- function(x) expr_poly(cm, x, move, moved)
  if (is.numeric(e) && length(e) == 1L && is.finite(e)) return(poly_num(as.numeric(e)))
  if (is.name(e) || (call_name(e) == "[" && is.name(e[[2L]]))) {
    out <- poly_atom(atom_key(cm, e))
    v <- as.character(if (is.name(e)) e else e[[2L]])
    if (is.null(move) || !v %in% moved) return(if (is.null(move) || !reads_any(e, moved)) out else cannot_prove())
    if (is.call(e) && reads_any(as.call(as.list(e)[-2L]), moved)) cannot_prove()
    return(moved_atom(cm, e, v, out, move))
  }
  if (!is.call(e)) cannot_prove()
  a <- call_args(e)
  fn <- call_name(e)
  if (fn == "(") return(self(a[[1L]]))
  if (fn == "+") return(if (length(a) == 1L) self(a[[1L]]) else poly_add(self(a[[1L]]), self(a[[2L]])))
  if (fn == "-") return(if (length(a) == 1L) poly_add(list(), self(a[[1L]]), -1) else poly_add(self(a[[1L]]), self(a[[2L]]), -1))
  if (fn == "*") return(poly_times(self(a[[1L]]), self(a[[2L]])))
  if (fn == "/") return(poly_times(self(a[[1L]]), poly_inverse(cm, a[[2L]], self(a[[2L]]), moved)))
  if (fn %in% c("^", "pow") && length(a) == 2L && whole_power(a[[2L]])) {
    n <- eval(a[[2L]])
    base <- self(a[[1L]])
    if (length(base) == 1L && n != 0) return(list(list(k = base[[1L]]$k^n, p = base[[1L]]$p * n)))
    if (n >= 1 && n <= 4) return(Reduce(poly_times, rep(list(base), n)))
  }
  # Other functions: when each argument itself does not change, the value of the function does not change
  for (x in a[vapply(a, reads_any, logical(1), vars = moved)]) if (!expr_invariant(cm, x, move, moved)) cannot_prove()
  poly_atom(atom_key(cm, e))
}

# Division by an expression: with only one term the exponents change sign, with several terms the whole is taken
# as one quantity (which must not change after the move)
poly_inverse <- function(cm, e, p, moved) {
  if (length(p) == 1L) return(list(list(k = 1 / p[[1L]]$k, p = -p[[1L]]$p)))
  if (reads_any(e, moved) && !poly_same(p, expr_poly(cm, e))) cannot_prove()
  poly_atom(atom_key(cm, e), -1)
}

expr_invariant <- function(cm, e, move, moved) {
  !reads_any(e, moved) || is.null(move) || poly_same(expr_poly(cm, e, move, moved), expr_poly(cm, e))
}

# v[...] after the move
moved_atom <- function(cm, e, v, old, move) {
  lead <- v == move$t
  if (move$type == "scale") {
    power <- if (lead) 1 else move$coef[[v]]
    return(poly_times(old, poly_atom("<S>", power)))
  }
  k <- if (!lead) move$coef[[v]] else if (is.null(move$by)) 1 else list(var = move$by, sign = 1)
  by <- if (is.list(k)) poly_times(poly_num(k$sign), poly_atom(atom_key(cm, same_place(cm, e, v, k$var)))) else poly_num(k)
  poly_add(old, poly_times(by, poly_atom("<D>")))
}

# e is an element of v. The element of w at the same position, by the same rules as apply_move(): w has only one
# value, is as large as v, or is the first dimension of v
same_place <- function(cm, e, v, w) {
  x <- cm$values[[v]]
  y <- cm$values[[w]]
  if (length(y) == 1L) return(as.name(w))
  if (identical(dim(x), dim(y)) && length(x) == length(y)) {
    if (is.name(e)) return(as.name(w))
    e[[2L]] <- as.name(w)
    return(e)
  }
  first <- if (is.call(e) && length(e) > 2L) e[[3L]]
  if (is.null(dim(y)) && identical(length(y), dim(x)[1L]) && length(e) == length(dim(x)) + 2L && !identical(first, quote(expr = ))) {
    return(call("[", as.name(w), first))
  }
  cannot_prove()
}

# The likelihood of declaration k does not change under this move
decl_invariant <- function(cm, move, k) {
  moved <- c(move$t, names(move$coef))
  d <- cm$ir$decls[[k]]
  # Quantities computed separately (mu <- ...) may read moved variables inside; they are not expanded here
  derived <- vapply(Filter(\(x) x$type != "stoch", cm$ir$decls), \(x) x$target, "")
  if (d$type != "stoch" || d$target %in% moved || any(all.vars(d$rhs) %in% derived)) return(FALSE)
  tryCatch({
    a <- as.list(d$rhs)[-1L]
    # Only the difference of the two arguments is read: cumulative logit is cut - eta, partial credit is disc * (eta
    # - cut)
    if (is_ordinal_dist(d$dist)) {
      own <- jaba.graph::ir_dist_args(d)
      a <- a[!names(a) %in% c("eta", "cut", "disc")]
      step <- call("-", own$eta, own$cut)
      a <- c(a, list(if (is.null(own$disc)) step else call("*", own$disc, step)))
    }
    all(vapply(a, expr_invariant, logical(1), cm = cm, move = move, moved = moved))
  }, jaba_cannot_prove = function(e) FALSE)
}

# This move does not change any declaration that it touches, and does not move elements fixed with fix()
move_invariant <- function(cm, move) !moves_fixed(cm, move) && all(vapply(move$decls, \(k) decl_invariant(cm, move, k), logical(1)))

# When D is added to v, this prior mean also goes up by exactly D
mean_follows <- function(cm, e, v) {
  move <- list(type = "shift", t = v, coef = list())
  tryCatch(poly_same(poly_add(expr_poly(cm, e, move, v), expr_poly(cm, e), -1), poly_atom("<D>")), jaba_cannot_prove = function(err) FALSE)
}

# The move would move elements fixed with fix()
moves_fixed <- function(cm, move) {
  hit <- function(v, k) {
    held <- !free_mask(cm, v, length(cm$values[[v]]))
    if (!any(held)) return(FALSE)
    if (move$type == "scale") return(any(cm$values[[v]][held] != 0))
    if (!is.list(k)) return(TRUE)
    # Places where the multiplier itself is fixed at 0 do not move
    w <- as.vector(cm$values[[k$var]])
    any(held & !rep_len(!free_mask(cm, k$var, length(w)) & w == 0, length(held)))
  }
  hit(move$t, if (is.null(move$by)) 1 else list(var = move$by)) || any(vapply(names(move$coef), \(v) hit(v, move$coef[[v]]), logical(1)))
}
