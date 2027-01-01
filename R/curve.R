# Weights of a smooth curve: w ~ normal(m, sd), and the data rows read Z %*% w ----------------------
#
# The matrix product makes every row read every element of w. An elementwise random walk moves very slowly, and
# when w is small sd is small too, so the two hold each other back.
# Here (sd, w) are drawn together: given the augmentation variables the conditional distribution of w is normal,
# so w can first be integrated out for one slice sampling step on log sd, and then w is drawn from the normal.
# The two steps together are a draw from the joint conditional distribution of (sd, w); the larger the part that
# does not depend on where sd started, the better the mixing.

# Whether a block of which each row reads several elements can be drawn as a whole and integrated out as a
# whole. If so, b$curve records what is needed, and the update of a block drawn together with its standard
# deviation is "curve":
# constant: Z does not depend on any unknown; joint: the standard deviations that can be drawn together with w
# (one entry per element), where cols are the elements of w that it governs
plan_curve <- function(cm, b) {
  v <- b$var
  b$basis <- basis_data(cm, v)
  k <- b$prior_decl
  prior <- cm$ir$decls[[k]]
  marked <- v %in% cm$latent$laplace
  if (prior$dist != "dnorm" || prior$truncated || v %in% c(names(cm$ordered), names(cm$fixed))) return(b)
  # Blocks with several units (one set of steps per item) stay as they were; only those marked with laplace() are
  # taken
  if (!marked && b$n_unit > 1 || b$n_elem > (if (marked) 1000 else 200) || length(b$children) == 0) return(b)
  ok <- vapply(b$children, \(ch) {
    fam <- cm$families[[ch$decl]]
    fam$type %in% c("logit", "probit", "gauss") && !isTRUE(ch$dynamic) &&
      !v %in% c(all.vars(fam$scale), all.vars(fam$size), all.vars(fam$tau))
  }, logical(1))
  if (!all(ok)) return(b)
  constant <- vapply(b$children, \(ch) curve_affine(cm, v, ch$decl), logical(1))
  if (anyNA(constant) || (!all(constant) && b$n_elem > 60)) return(b)
  b$curve <- list(constant = all(constant), joint = curve_scales(cm, v, k), cache = new.env(parent = emptyenv()))
  # Without a standard deviation that can be drawn together it is an ordinary coefficient vector ("coef",
  # R/exact_steps.R, at most 200 elements)
  if (length(b$curve$joint) > 0 || b$n_elem > 200) b$update <- "curve"
  b
}

# Whether eta is c0 + Z w. NA: no. TRUE: yes, and Z is constant. FALSE: yes, but Z changes with other unknowns.
# Looks only at the expression
curve_affine <- function(cm, v, k) {
  eta <- cm$families[[k]]$eta
  if (!affine_in(eta, v)) return(NA)
  reads <- intersect(slope_reads(eta, v), cm$est_vars)
  !any(vapply(reads, \(w) any(free_mask(cm, w, length(cm$values[[w]]))), logical(1)))
}

curve_eta <- function(cm, k, v, values, u) {
  values[[v]][] <- u
  eval_decl(cm, k, cm$families[[k]]$eta, values)
}

# The elements of the standard deviation of w that can be drawn together with w: the prior sd is an element of
# some variable, and only the prior of w reads that element
curve_scales <- function(cm, v, k) {
  fam <- cm$families[[k]]
  s <- intersect(all.vars(fam$scale), cm$est_vars)
  # sd must be exactly that element: max(s, 0.1) also looks like s when s is large
  if (length(s) != 1 || !only_reads(fam$scale, s) || s %in% c(all.vars(fam$eta), names(cm$fixed), names(cm$ordered)) || is_discrete_var(cm, s)) return(list())
  pk <- defining_decl(cm, s)
  if (cm$ir$decls[[pk]]$dist %in% c("ddirch", "dmnorm", mat_dists) || !all(block_support(cm, pk)[1] >= 0)) return(list())
  reads <- var_reads(cm, s)
  row <- reads$row - cm$ir$gid0[k]
  mine <- cm$ir$row_decl[reads$row] == k
  if (sum(mine) != cm$ir$decls[[k]]$n_rows || anyDuplicated(row[mine])) return(list())
  elem <- integer(sum(mine))
  elem[row[mine]] <- reads$elem[mine]
  values <- cm$values
  for (i in 1:2) {
    x <- stats::runif(length(values[[s]]), 0.5, 2)
    values[[s]][] <- x
    if (!isTRUE(max(abs(eval_decl(cm, k, fam$scale, values) - x[elem])) < 1e-12)) return(list())
  }
  only_here <- setdiff(elem, reads$elem[!mine])
  lapply(sort(only_here), \(e) {
    list(var = s, elem = e, cols = cm$elem_of_row[[k]][elem == e], prior_decl = pk, prior_row = match(e, cm$elem_of_row[[pk]]))
  })
}

# Z of declaration k (rows x elements of w). Computed only once when Z is constant
curve_Z <- function(cm, b, k, values) {
  key <- as.character(k)
  if (!is.null(b$curve$cache[[key]])) return(b$curve$cache[[key]])
  n <- b$n_elem
  e0 <- curve_eta(cm, k, b$var, values, 0)
  Z <- vapply(seq_len(n), \(j) as.numeric(curve_eta(cm, k, b$var, values, replace(numeric(n), j, 1)) - e0), numeric(length(e0)))
  Z <- matrix(Z, ncol = n)
  if (b$curve$constant) b$curve$cache[[key]] <- Z
  Z
}

# Precision M and linear term h of the data for w (without the prior of w): the log density is -w'Mw / 2 + h'w.
# aug holds the augmentation variables
curve_parts <- function(cm, b, values, aug) {
  M <- matrix(0, b$n_elem, b$n_elem)
  h <- numeric(b$n_elem)
  for (ch in b$children) {
    k <- ch$decl
    fam <- cm$families[[k]]
    Z <- curve_Z(cm, b, k, values)
    c0 <- curve_eta(cm, k, b$var, values, 0)
    y <- decl_target(cm, k, values)
    if (fam$type == "logit") {
      om <- aug[[as.character(k)]]
      lin <- y - eval_decl_short(cm, k, fam$size, values) / 2 - om * c0
    } else if (fam$type == "probit") {
      om <- 1
      lin <- aug[[as.character(k)]] - c0
    } else {
      om <- 1 / eval_decl_short(cm, k, fam$scale, values)^2
      lin <- om * ((if (fam$log_response) log(y) else y) - c0)
    }
    if (length(om) == 1 && b$curve$constant) {
      key <- paste0("ZZ", k)
      if (is.null(b$curve$cache[[key]])) b$curve$cache[[key]] <- crossprod(Z)
      M <- M + om * b$curve$cache[[key]]
    } else {
      M <- M + crossprod(Z, om * Z)
    }
    h <- h + drop(crossprod(Z, lin))
  }
  list(M = M, h = h)
}

# Mean and standard deviation of the prior of w, in the order of the elements
curve_prior <- function(cm, b, values) {
  a <- decl_args(cm, b$prior_decl, values)
  e <- cm$elem_of_row[[b$prior_decl]]
  mean <- numeric(b$n_elem)
  sd <- rep(1, b$n_elem)
  mean[e] <- a$mean
  sd[e] <- a$sd
  list(mean = mean, sd = sd)
}

# One standard deviation s and the weights w[cols] that it governs. d = w - mean; given s, the precision of d is
# Q diag(l + 1 / s^2) Q' and the linear term is Q g. log_sd(s): log conditional density of s after d is
# integrated out
curve_group <- function(cm, values, part, prior, j, w) {
  i <- j$cols
  M <- part$M[i, i, drop = FALSE]
  h <- part$h[i] - drop(part$M[i, -i, drop = FALSE] %*% w[-i]) - drop(M %*% prior$mean[i])
  e <- eigen(M, symmetric = TRUE)
  l <- pmax(e$values, 0)
  g <- drop(crossprod(e$vectors, h))
  log_prior <- function(s) {
    values[[j$var]][j$elem] <- s
    decl_loglik(cm, j$prior_decl, values)[j$prior_row]
  }
  list(Q = e$vectors, l = l, g = g, log_sd = \(s) log_prior(s) - 0.5 * sum(log1p(l * s^2)) + 0.5 * sum(g^2 / (l + 1 / s^2)))
}

# Draws (sd, w) together. Standard deviations that cannot be drawn together are taken as known, and w is still
# drawn as a whole from the normal
curve_draw <- function(cm, b, state) {
  values <- state$values
  part <- curve_parts(cm, b, values, state$aug)
  prior <- curve_prior(cm, b, values)
  w <- as.numeric(values[[b$var]])
  for (j in b$curve$joint) {
    p <- curve_group(cm, values, part, prior, j, w)
    s <- exp(slice_step(\(t) p$log_sd(exp(t)) + t, log(max(values[[j$var]][j$elem], 1e-300))))
    q <- p$l + 1 / s^2
    # The random numbers are first rotated onto the eigenvectors: the drawn value does not depend on the signs of
    # the eigenvectors
    w[j$cols] <- prior$mean[j$cols] + drop(p$Q %*% (p$g / q + drop(crossprod(p$Q, stats::rnorm(length(q)))) / sqrt(q)))
    values[[j$var]][j$elem] <- s
  }
  i <- curve_rest(b)
  if (length(i) > 0) {
    p <- curve_rest_part(b, part, prior, i, w)
    w[i] <- backsolve(p$R, forwardsolve(t(p$R), p$h) + stats::rnorm(length(i)))
  }
  values[[b$var]][] <- w
  state$values <- values
  state
}

curve_rest <- function(b) setdiff(seq_len(b$n_elem), unlist(lapply(b$curve$joint, `[[`, "cols")))

curve_rest_part <- function(b, part, prior, i, w) {
  R <- chol(part$M[i, i, drop = FALSE] + diag(1 / prior$sd[i]^2, length(i)))
  list(R = R, h = part$h[i] - drop(part$M[i, -i, drop = FALSE] %*% w[-i]) + prior$mean[i] / prior$sd[i]^2)
}

# One slice sampling step (Neal, 2003): step out, then shrink. At most m steps outwards, split at random between
# left and right, so the target distribution is still kept
slice_step <- function(f, x, width = 1, m = 100) {
  y <- f(x) - stats::rexp(1)
  left <- x - stats::runif(1, 0, width)
  right <- left + width
  n_left <- floor(stats::runif(1, 0, m))
  n_right <- m - 1 - n_left
  while (n_left > 0 && isTRUE(f(left) > y)) {
    left <- left - width
    n_left <- n_left - 1
  }
  while (n_right > 0 && isTRUE(f(right) > y)) {
    right <- right + width
    n_right <- n_right - 1
  }
  repeat {
    new <- stats::runif(1, left, right)
    if (isTRUE(f(new) > y) || right - left < 1e-12) return(if (isTRUE(f(new) > y)) new else x)
    if (new < x) left <- new else right <- new
  }
}

# Standard deviations that are drawn together with w no longer need their own step. When the user replaces the
# step of the standard deviation, w draws only itself
curve_own <- function(own) {
  done <- list()
  for (v in names(own)[vapply(own, \(b) identical(b$update, "curve"), logical(1))]) {
    joint <- Filter(\(j) j$var %in% names(own) && is.null(own[[j$var]]$own), own[[v]]$curve$joint)
    own[[v]]$curve$joint <- joint
    for (j in joint) done[[j$var]] <- c(done[[j$var]], j$elem)
  }
  for (s in names(done)) if (setequal(done[[s]], seq_len(own[[s]]$n_elem))) own[[s]] <- NULL
  own
}

# cond_ecm() and the grid sampler have no such step: when w is not marked with laplace(), the elementwise Newton
# step is used
curve_blocks_numeric <- function(plan) {
  for (v in names(plan)) if (identical(plan[[v]]$update, "curve")) plan[[v]]$update <- "mh"
  plan
}

