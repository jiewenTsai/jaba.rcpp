# Joint step for item parameters: discrimination and difficulty, the two normal blocks of an item, are proposed
# together, augmentation variables integrated out ----------------
#
# Given theta, (a, b) of the 2PL are highly correlated (for easy items a curved ridge), and drawing them one by
# one from the PG conditional distributions moves slowly. This step proposes the two parameters of each item
# together: N(x + G(x)^-1 g(x), G(x)^-1), where g is the gradient of the log posterior and G is the Fisher
# information plus the part of the prior. The proposal depends on the position, so the acceptance rate uses the
# proposal densities of both directions. The target has no PG (or Albert-Chib) variables, so the step must come
# before the augmentation variables. It is an extra step: a and b are still drawn once each from their
# conditional distributions afterwards.
#
# eta = e0 + a t + b u + a b w. With w = 0 the coordinates are (a, b); with u = 0 the coordinates are (a, d),
# d = a b (the intercept of a (theta - b)). The logit likelihood is log-concave in (a, d); the prior is still
# the one of (a, b), with an additional Jacobian 1 / |a|

# Whether two blocks can form an item step: the same declarations, every row reads the same number, and the
# predictor has the form above. Returns the group when they can, otherwise NULL
item_group <- function(cm, a, b) {
  if (is.null(item_key(a)) || !identical(item_key(a), item_key(b))) return(NULL)
  forms <- unique(vapply(a$children, \(ch) item_form(cm$families[[ch$decl]]$eta, a$var, b$var), character(1)))
  if (length(forms) != 1 || forms == "none") return(NULL)
  vars <- c(a$var, b$var)
  if (forms == "second") vars <- rev(vars)
  list(kind = "item", vars = vars, form = if (forms == "linear") "linear" else "product", name = paste(vars, collapse = " + "))
}

# For comparison: the declarations that read the block and the number of each row. NULL for blocks that cannot
# enter an item step
item_key <- function(b) {
  ok <- b$update == "normal" && length(b$mvn_children) == 0 && length(b$children) > 0 && is.null(b$cut) &&
    all(vapply(b$children, \(ch) ch$type %in% c("logit", "probit") && !isTRUE(ch$dynamic) && !isTRUE(ch$multi), logical(1)))
  if (ok) c(list(b$n_elem), lapply(b$children, \(ch) list(ch$decl, ch$elem)))
}

# Form of the predictor. The two variables are each linear (item_key() accepts only normal blocks), so
# eta = e0 + a t + b u + a b w; see which term is always 0: w = 0 is "linear", u = 0 is "first" (b is not read
# when a is 0), t = 0 is "second"
item_form <- function(eta, a, b) {
  if (affine_in(eta, c(a, b))) return("linear")
  if (!b %in% offset_reads(eta, a)) return("first")
  if (!a %in% offset_reads(eta, b)) return("second")
  "none"
}

# Automatic search: every two (exactly two) normal blocks that are read in exactly the same way
find_item_groups <- function(cm, blocks) {
  keys <- Filter(Negate(is.null), lapply(blocks, item_key))
  used <- character()
  out <- list()
  for (v in names(keys)) {
    if (v %in% used) next
    same <- names(keys)[vapply(keys, identical, logical(1), y = keys[[v]])]
    used <- c(used, same)
    if (length(same) != 2) next
    g <- item_group(cm, blocks[[same[1]]], blocks[[same[2]]])
    if (!is.null(g)) out <- c(out, list(c(g, auto = TRUE)))
  }
  out
}

# The parts that do not change within one sweep: coefficients of the predictor, prior, bounds
item_target <- function(cm, plan, g, values) {
  a <- plan[[g$vars[1]]]
  b <- plan[[g$vars[2]]]
  n <- a$n_elem
  ta <- affine_step(a, values)
  tb <- affine_step(b, values)
  rows <- lapply(a$children, \(ch) {
    k <- ch$decl
    fam <- cm$families[[k]]
    # One of w and u is 0, so three evaluations are enough
    eta <- function(x, y) {
      values[[a$var]][] <- x * ta
      values[[b$var]][] <- y * tb
      eval_decl(cm, k, fam$eta, values)
    }
    e0 <- eta(0, 0)
    e1 <- eta(1, 0)
    s <- if (g$form == "linear") (eta(0, 1) - e0) / tb else (eta(1, 1) - e1) / (ta * tb)
    list(link = as.integer(fam$type == "probit"), y = dbl(decl_target(cm, k, values)),
      size = if (fam$type == "logit") dbl(eval_decl_short(cm, k, fam$size, values)) else 1,
      e0 = e0, t = (e1 - e0) / ta, s = s, elem = as.integer(ch$elem))
  })
  prior <- lapply(list(a, b), \(x) {
    k <- x$prior_decl
    e <- cm$elem_of_row[[k]]
    p <- decl_args(cm, k, values)
    put <- function(z, fill) replace(rep(fill, n), e, z)
    bounds <- if (cm$ir$decls[[k]]$truncated) decl_bounds(cm, k, values) else list(lower = -Inf, upper = Inf)
    list(mean = put(p$mean, 0), prec = put(1 / p$sd^2, 1), lower = put(bounds$lower, -Inf), upper = put(bounds$upper, Inf))
  })
  product <- g$form == "product"
  # x holds the n × 2 coordinates (a, d). Returns the log target, the gradient and G (one row per item)
  function(x) {
    y1 <- x[, 1]
    y2 <- if (product) x[, 2] / x[, 1] else x[, 2]
    s <- 0
    for (r in rows) s <- s + .item_terms(r$link, r$y, r$size, r$e0, r$t, r$s, x[, 1], x[, 2], r$elem)
    ea <- (y1 - prior[[1]]$mean) * prior[[1]]$prec
    eb <- (y2 - prior[[2]]$mean) * prior[[2]]$prec
    f <- s[, 1] - 0.5 * (y1 - prior[[1]]$mean) * ea - 0.5 * (y2 - prior[[2]]$mean) * eb
    da <- if (product) -y2 / y1 else 0
    dd <- if (product) 1 / y1 else 1
    if (product) f <- f - log(abs(y1))
    f[!(y1 >= prior[[1]]$lower & y1 <= prior[[1]]$upper & y2 >= prior[[2]]$lower & y2 <= prior[[2]]$upper)] <- -Inf
    pb <- prior[[2]]$prec
    list(f = f, g1 = s[, 2] - ea - eb * da - (if (product) 1 / y1 else 0), g2 = s[, 3] - eb * dd,
      G11 = s[, 4] + prior[[1]]$prec + pb * da^2, G12 = s[, 5] + pb * da * dd, G22 = s[, 6] + pb * dd^2)
  }
}

# One step of Fisher scoring: x + G^-1 g, and the determinant of G
item_center <- function(x, p) {
  det <- p$G11 * p$G22 - p$G12^2
  list(m = cbind(x[, 1] + (p$G22 * p$g1 - p$G12 * p$g2) / det, x[, 2] + (p$G11 * p$g2 - p$G12 * p$g1) / det), det = det)
}

item_logq <- function(x, m, p, det) {
  r1 <- x[, 1] - m[, 1]
  r2 <- x[, 2] - m[, 2]
  0.5 * log(det) - 0.5 * (p$G11 * r1^2 + 2 * p$G12 * r1 * r2 + p$G22 * r2^2)
}

item_step <- function(cm, plan, g, state) {
  values <- state$values
  va <- g$vars[1]
  vb <- g$vars[2]
  n <- length(values[[va]])
  free <- free_mask(cm, va, n) & free_mask(cm, vb, n)
  a <- as.vector(values[[va]])
  b <- as.vector(values[[vb]])
  product <- g$form == "product"
  target <- item_target(cm, plan, g, values)
  x <- cbind(a, if (product) a * b else b)
  now <- target(x)
  c0 <- item_center(x, now)
  # G = U'U, U^-1 z ~ N(0, G^-1)
  z <- matrix(stats::rnorm(2 * n), n)
  u11 <- sqrt(now$G11)
  z2 <- z[, 2] / sqrt(c0$det / now$G11)
  x_new <- c0$m + cbind((z[, 1] - now$G12 / u11 * z2) / u11, z2)
  bad <- !is.finite(rowSums(x_new)) | x_new[, 1] == 0
  x_new[bad, ] <- x[bad, ]
  new <- target(x_new)
  c1 <- item_center(x_new, new)
  log_ratio <- suppressWarnings(new$f - now$f + item_logq(x, c1$m, new, c1$det) - item_logq(x_new, c0$m, now, c0$det))
  accept <- log(stats::runif(n)) < log_ratio
  accept <- accept & !is.na(accept) & !bad & free
  values[[va]][accept] <- x_new[accept, 1]
  values[[vb]][accept] <- if (product) x_new[accept, 2] / x_new[accept, 1] else x_new[accept, 2]
  state$values <- values
  old <- state$together[[g$name]] %||% c(0, 0)
  state$together[[g$name]] <- old + c(sum(accept), sum(free))
  state
}

