# Draws from the declarations of a model, for the checks that need data and parameters from the prior (cond_geweke(),
# calibration_p()). How to draw from one distribution is in jaba.graph::ir_dist(); here is only what a declaration adds:
# bounds, limits of censor(), ordered(), and rows of multi_normal() with fixed elements

# One draw for every row of declaration k, in the order of cm$def_elems
decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (is_cat_dist(d$dist)) return(draw_rows_cat(log(cat_prob_matrix(cm, k, values))))
  if (is_ordinal_dist(d$dist)) {
    a <- ordinal_args(cm, k, values)
    return(draw_rows_cat(ordinal_logp(d$dist, a$eta, a$cut, a$disc)))
  }
  if (d$dist %in% mat_dists) return(jaba.graph::ir_dist(d$dist)$rand(1, mat_prior(cm, k, values)))
  if (d$dist == "dmnorm") return(mvn_simulate(cm, k, values))
  if (d$dist == "ddirch") {
    a <- ddirch_alpha(cm, k, values)
    return(unlist(lapply(ddirch_rows(cm, k), \(e) rdirichlet_safe(a[e]))))
  }
  if (d$target %in% names(cm$ordered) && !ordered_exchangeable(cm, k, values)) return(ordered_simulate(cm, k, values))
  decl_draw(cm, k, values)
}

# Draws each row independently, without looking at ordered()
decl_draw <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- decl_args(cm, k, values)
  n <- d$n_rows
  if (startsWith(d$dist, "d_cens_")) {
    x <- jaba.graph::ir_dist(sub("^d_cens_", "", d$dist))$rand(n, args)
    return(pmin(pmax(x, args$cens_lo), args$cens_hi))
  }
  rand <- jaba.graph::ir_dist(d$dist)$rand
  if (!d$truncated) return(rand(n, args))
  b <- decl_bounds(cm, k, values)
  if (d$dist == "dnorm") return(.draw_tgauss(1 / args$sd^2, args$mean / args$sd^2, b$lower, b$upper))
  out <- rep(NA_real_, n)
  for (tries in 1:10000) {
    todo <- which(is.na(out))
    if (length(todo) == 0) break
    x <- rand(length(todo), lapply(args, \(a) a[todo]))
    ok <- x >= b$lower[todo] & x <= b$upper[todo]
    out[todo[ok]] <- x[ok]
  }
  out
}

# Rows of multi_normal(): only the free elements are drawn
mvn_simulate <- function(cm, k, values) {
  pr <- mvn_prior(cm, k, values)
  x <- row_values(cm, k, values)
  for (i in seq_len(nrow(x))) {
    f <- if (is.null(pr$free)) rep(TRUE, ncol(x)) else pr$free[i, ]
    x[i, f] <- pr$mean[i, f] + backsolve(chol(mvn_prec_of(pr, i)[f, f, drop = FALSE]), stats::rnorm(sum(f)))
  }
  as.numeric(t(x))
}

# The elements have different priors: a stretch that is not increasing is drawn again
ordered_simulate <- function(cm, k, values) {
  v <- cm$ir$decls[[k]]$target
  if (ordered_reads_unknown(cm, k)) {
    stop(sprintf(paste("jaba: `%s` cannot be simulated from its prior: its elements have different priors with unknown parameters,",
      "and the ordered() density is not divided by the probability of the order"), v), call. = FALSE)
  }
  e <- cm$elem_of_row[[k]]
  slice <- cm$ordered[[v]]$slice[e]
  out <- decl_draw(cm, k, values)
  for (tries in 1:10000) {
    o <- order(slice, e)
    bad <- unique(slice[o][-1][diff(slice[o]) == 0 & diff(out[o]) <= 0])
    if (length(bad) == 0) return(out)
    new <- decl_draw(cm, k, values)
    out[slice %in% bad] <- new[slice %in% bad]
  }
  stop(sprintf("jaba: draws of `%s` from its prior are almost never in increasing order", v), call. = FALSE)
}
