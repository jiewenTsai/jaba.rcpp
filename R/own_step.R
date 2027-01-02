# The user's own steps: ecm(m_step = ) and gibbs(draw_step = ), R functions or functions compiled by Rcpp ----------------

# The values given to the user are a new copy: NumericVector of C++ does not copy, so changing x in place would change the
# values held by the engine.
# Always double; one-dimensional ones have no dim, those with two or more dimensions (threshold matrices) keep dim; no
# names
own_copy <- function(x) {
  if (!is.numeric(x)) return(x)
  out <- as.vector(x) + 0
  if (length(dim(x)) > 1) dim(out) <- dim(x)
  out
}

# target(x): the log density of each element (of each unit in blocks that share units), with the other values unchanged.
# The elements of fix() always keep their original value, so this is also right when a whole unit is proposed together
# and accepted together. density(values) is the target of the engine
own_target <- function(cm, b, values, density) {
  function(x) {
    if (length(x) != b$n_elem) stop(sprintf("target() of `%s` needs %d values, not %d", b$var, b$n_elem, length(x)), call. = FALSE)
    values[[b$var]][] <- as.numeric(x)
    # When called from C++, the state of the user's random numbers must not move (src/own_step.cpp)
    .hold_rng(TRUE)
    on.exit(.hold_rng(FALSE))
    as.vector(density(enforce_fixed(cm, values)))
  }
}

# The target for drawing: -Inf when outside the support or when it cannot be computed
draw_target <- function(cm, b, values) {
  own_target(cm, b, values, \(values) {
    out <- suppressWarnings(block_target(cm, b, values))
    out[is.na(out)] <- -Inf
    out
  })
}

check_own_list <- function(steps, call, arg) {
  if (!is.list(steps) || is.null(names(steps)) || !all(vapply(steps, is.function, NA))) {
    stop(sprintf("%s: `%s` must be a list of functions with the names of variables, such as list(b = f)", call, arg), call. = FALSE)
  }
  twice <- names(steps)[duplicated(names(steps))]
  if (length(twice) > 0) stop(sprintf("%s: `%s` has two functions for `%s`", call, arg, twice[1]), call. = FALSE)
  # The engine calls the function by position
  given <- c("x", "target", "values", if (arg == "m_step") "posterior")
  for (v in names(steps)) {
    has <- names(formals(args(steps[[v]])))
    if (!"..." %in% has && length(has) < length(given)) {
      stop(sprintf("%s: the function for `%s` in `%s` is called with %d arguments and takes %d. Write function(%s), or end it with `...`",
        call, v, arg, length(given), length(has), paste(given, collapse = ", ")), call. = FALSE)
    }
  }
}

# Puts the user's draw steps into the plan: the block is treated as one without a closed form ("mh"), b$own is the user's
# function, and merged steps that contain it are removed.
# Whether it can be used is decided from the plan alone
plan_draw_step <- function(cm, plan, draw_step) {
  if (length(draw_step) == 0) return(plan)
  check_own_list(draw_step, "gibbs()", "draw_step")
  no <- \(...) stop("gibbs(): `draw_step` ", sprintf(...), call. = FALSE)
  if (!is.null(cm$cml)) no("is not available after condition_out()")
  if (length(attr(plan, "cut")) > 0) no("is not available after cut_from()")
  for (v in names(draw_step)) {
    b <- plan[[v]]
    if (v %in% names(held_whole(cm))) no("cannot draw `%s`: fix() holds all of it", v)
    if (is.null(b)) no("names `%s`, which is not an unknown of the model.%s The unknowns are: %s", v, did_you_mean(v, names(plan)), paste(names(plan), collapse = ", "))
    if (!b$update %in% c(grid_updates, "curve") || length(b$mvn_children) > 0) {
      no("cannot draw `%s`: it is %s", v, switch(b$update, discrete = , discrete_joint = "discrete", dirichlet = "a vector of probabilities",
        mvnormal = "a vector with a multi_normal() prior", invwishart = , wishart = "a covariance or precision matrix", "read by the mean of a multi_normal()"))
    }
    plan[[v]][c("update", "own")] <- list("mh", draw_step[[v]])
    plan[[v]]$exact <- NULL
  }
  attr(plan, "groups") <- Filter(\(g) !any(c(g$vars, g$out) %in% names(draw_step)), attr(plan, "groups"))
  plan
}

# The user's draw step. f(x, target, values) returns the new values. The engine checks that the count is right, that they
# are finite and inside the support; values with density 0 are not accepted.
# accepted / tries count how often it moved; when it never moved, check_moved() stops
own_draw <- function(cm, b, state) {
  v <- b$var
  now <- state$values[[v]]
  target <- draw_target(cm, b, state$values)
  new <- b$own(own_copy(now), target, lapply(state$values, own_copy))
  if (!is.numeric(new) || length(new) != b$n_elem || !all(is.finite(new))) {
    stop(sprintf("gibbs(): the draw step for `%s` must return %d finite number%s", v, b$n_elem, if (b$n_elem == 1) "" else "s"), call. = FALSE)
  }
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  values <- state$values
  values[[v]][] <- as.numeric(new)
  values <- enforce_fixed(cm, values)
  x <- as.vector(values[[v]])
  bad <- free & (x <= sup_side(b$support, 1) | x >= sup_side(b$support, 2))
  if (!any(bad)) {
    unit <- block_unit(b)
    bad <- free & !is.finite(target(x))[unit]
    # The density at the starting point may be 0: not having left it yet is not an error
    if (any(bad)) bad <- bad & is.finite(target(now))[unit]
  }
  if (any(bad)) {
    e <- which(bad)[1]
    stop(sprintf("gibbs(): the draw step for `%s` returned %s = %s, where the density is 0", v, elem_names(v, b$n_elem, cm)[e], format(x[e])), call. = FALSE)
  }
  state$accepted[[v]] <- state$accepted[[v]] + (x != as.vector(now))
  state$tries[[v]] <- state$tries[[v]] + free
  state$values <- values
  state
}
