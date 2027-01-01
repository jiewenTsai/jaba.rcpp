# Multivariate normal blocks and conjugate blocks of covariance matrices (CFA, SEM, multidimensional theta) ------
#
# - mvnormal: a variable whose prior is dmnorm (each row defines a D-dimensional vector, called a unit). Every
#   declaration that reads it is logit, probit or normal, each of its rows reads only elements of the same unit, and the
#   linear predictor is affine in this unit: eta = c0 + c' x_i (c can have several nonzero entries; cross-loadings and
#   multidimensional IRT are both allowed). The conditional distribution is
#   a separate multivariate normal for each unit: Q_i = P0 + Σ h c c', b_i = P0 m_i + Σ c t.
# - invwishart: the prior is dinvwish(df, scale = Ψ), every declaration that reads it is dmnorm(cov = Φ), and the mean
#   does not contain Φ. Conditional distribution IW(df + n, Ψ + Σ (x - m)(x - m)').
# - wishart: the prior is dwish(df, scale = S), and every declaration that reads it is dmnorm(prec = P).
#   Conditional distribution W(df + n, (S^-1 + Σ (x - m)(x - m)')^-1).

vec_dists <- c("ddirch", "dmnorm", "dinvwish", "dwish")
mat_dists <- c("dinvwish", "dwish")

# ---- Evaluation -----------------------------------------------------------------

# A matrix expression at row i of declaration k (or shared by all rows when it contains no index variable)
eval_mat <- function(cm, k, expr, values, i = 1) {
  d <- cm$ir$decls[[k]]
  env <- eval_env(cm, values)
  index <- if (any(all.vars(expr) %in% d$index_names)) grid_row(cm, k, i) else list()
  m <- eval(expr, index, env)
  m <- as.matrix(m)
  if (nrow(m) != ncol(m)) m <- matrix(m, sqrt(length(m)))
  m
}

mat_depends_on_row <- function(cm, k, expr) any(all.vars(expr) %in% cm$ir$decls[[k]]$index_names)

# The mean of a dmnorm declaration (n_rows × D) and the precision matrix of each row (computed only once when shared)
mvn_prior <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- jaba.graph::ir_dist_args(d)
  mean <- eval_decl_mat(cm, k, args$mean, values)
  expr <- if (!is.null(args$cov)) args$cov else args$prec
  is_cov <- !is.null(args$cov)
  one <- function(i) {
    m <- eval_mat(cm, k, expr, values, i)
    if (is_cov) inverse_cov(m) else m
  }
  shared <- !mat_depends_on_row(cm, k, expr)
  free <- mvn_free(cm, k)
  if (!is.null(free)) {
    prec <- mvn_margin_prec(free, shared, \(i) {
      m <- eval_mat(cm, k, expr, values, i)
      if (is_cov) m else solve(m)
    })
    return(list(mean = mean, prec = prec, shared = FALSE, free = free))
  }
  prec <- if (shared) list(one(1)) else lapply(seq_len(d$n_rows), one)
  list(mean = mean, prec = prec, shared = shared)
}

# fix() fixed only a part of some rows: which elements of each row are free (rows × D). NULL when there is no such row
mvn_free <- function(cm, k) {
  fx <- cm$fixed[[cm$ir$decls[[k]]$target]]
  if (is.null(fx)) return(NULL)
  free <- is.na(row_values(cm, k, stats::setNames(list(fx), cm$ir$decls[[k]]$target)))
  if (all(free)) NULL else free
}

# The prior of such a row is the marginal distribution of the free elements: the precision matrix is "the inverse of the
# sub-covariance matrix", and the rows and columns of the fixed elements are 0
mvn_margin_prec <- function(free, shared, cov_of) {
  margin <- function(m, f) {
    P <- matrix(0, length(f), length(f))
    P[f, f] <- solve(m[f, f, drop = FALSE])
    P
  }
  if (!shared) return(lapply(seq_len(nrow(free)), \(i) margin(cov_of(i), free[i, ])))
  m <- cov_of(1)
  key <- apply(free, 1, \(f) paste(which(f), collapse = " "))
  first <- which(!duplicated(key))
  lapply(first, \(i) margin(m, free[i, ]))[match(key, key[first])]
}

# Inverse of a covariance matrix. When it is nearly singular, solve() stops or the result is not symmetric: compute from
# the Cholesky factor instead
inverse_cov <- function(m) {
  P <- tryCatch(solve(m), error = identity)
  if (!inherits(P, "error") && !isTRUE(max(abs(P - t(P))) > 1e-10 * max(abs(P)))) return(P)
  other <- tryCatch(chol2inv(chol((m + t(m)) / 2)), error = function(e) NULL)
  other %||% if (inherits(P, "error")) stop(P) else P
}

# Lower triangular A such that A A' is the inverse of the precision matrix Q. When the covariance matrix is nearly
# singular (a variance of 0, a correlation of 1 or -1), the rounding error of the inverse is larger than the smallest
# variance: chol() stops or gives a wrong standard deviation, and the objective on the grid is wrong. Then compute from
# the Cholesky factor of Q itself
inverse_root <- function(Q) {
  A <- tryCatch(t(chol(solve(Q))), error = function(e) NULL)
  if (!is.null(A) && max(abs(crossprod(A, Q %*% A) - diag(nrow(Q)))) < 1e-7) return(A)
  s <- 1 / sqrt(diag(Q))
  R <- Q * outer(s, s)
  R <- (R + t(R)) / 2
  U <- tryCatch(chol(R), error = function(e) NULL)
  half <- s * if (!is.null(U)) backsolve(U, diag(nrow(Q))) else {
    ev <- eigen(R, symmetric = TRUE)
    sweep(ev$vectors, 2, sqrt(pmax(ev$values, 1e-14 * ev$values[1])), "/")
  }
  L <- qr.R(qr(t(half)))
  t(L * ifelse(diag(L) < 0, -1, 1))
}

mvn_prec_of <- function(pr, i) if (pr$shared) pr$prec[[1]] else pr$prec[[i]]

# The values of each row of a vector-valued declaration (n_rows × D)
row_values <- function(cm, k, values) {
  e <- cm$row_elems[[k]]
  matrix(values[[cm$ir$decls[[k]]$target]][unlist(e)], nrow = length(e), byrow = TRUE)
}

mvn_loglik <- function(cm, k, values) {
  pr <- tryCatch(mvn_prior(cm, k, values), error = function(e) NULL)
  if (is.null(pr)) return(rep(-Inf, cm$ir$decls[[k]]$n_rows))
  x <- row_values(cm, k, values)
  r <- x - pr$mean
  D <- ncol(x)
  log_det_pd <- function(P) {
    if (!all(is.finite(P)) || max(abs(P - t(P))) > 1e-8 * (1 + max(abs(P)))) return(NA_real_)
    R <- tryCatch(chol((P + t(P)) / 2), error = function(e) NULL)
    if (is.null(R)) NA_real_ else 2 * sum(log(diag(R)))
  }
  if (pr$shared) {
    P <- pr$prec[[1]]
    ld <- log_det_pd(P)
    if (is.na(ld)) return(rep(-Inf, nrow(x)))
    return(0.5 * ld - D / 2 * log(2 * pi) - 0.5 * rowSums((r %*% P) * r))
  }
  vapply(seq_len(nrow(x)), \(i) {
    P <- mvn_prec_of(pr, i)
    f <- if (is.null(pr$free)) rep(TRUE, D) else pr$free[i, ]
    ld <- log_det_pd(P[f, f, drop = FALSE])
    if (is.na(ld)) -Inf else as.numeric(0.5 * ld - sum(f) / 2 * log(2 * pi) - 0.5 * crossprod(r[i, ], P %*% r[i, ]))
  }, numeric(1))
}

# The parameters of a matrix prior (df, scale) and the matrix on the left-hand side
mat_prior <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- jaba.graph::ir_dist_args(d)
  list(df = as.numeric(eval_mat(cm, k, args$df, values))[1], scale = eval_mat(cm, k, args$scale, values))
}

mat_value <- function(cm, v, values) {
  x <- values[[v]]
  matrix(x, sqrt(length(x)))
}

lmgamma <- function(p, a) p * (p - 1) / 4 * log(pi) + sum(lgamma(a + (1 - seq_len(p)) / 2))

dinvwish_log <- function(x, df, psi) {
  p <- nrow(x)
  if (any(!is.finite(x)) || any(eigen(x, symmetric = TRUE, only.values = TRUE)$values <= 0)) return(-Inf)
  df / 2 * determinant(psi)$modulus - (df + p + 1) / 2 * determinant(x)$modulus -
    sum(diag(psi %*% solve(x))) / 2 - df * p / 2 * log(2) - lmgamma(p, df / 2)
}

dwish_log <- function(x, df, scale) {
  p <- nrow(x)
  if (any(!is.finite(x)) || any(eigen(x, symmetric = TRUE, only.values = TRUE)$values <= 0)) return(-Inf)
  (df - p - 1) / 2 * determinant(x)$modulus - sum(diag(solve(scale, x))) / 2 - df * p / 2 * log(2) -
    df / 2 * determinant(scale)$modulus - lmgamma(p, df / 2)
}

rinvwish <- function(df, psi) solve(stats::rWishart(1, df, solve(psi))[, , 1])

# Log density and draws of vector-valued declarations (called by vec_decl_loglik() and vec_decl_simulate())
mvn_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dmnorm") return(mvn_loglik(cm, k, values))
  a <- mat_prior(cm, k, values)
  x <- mat_value(cm, d$target, values)
  if (d$dist == "dinvwish") return(as.numeric(dinvwish_log(x, a$df, a$scale)))
  as.numeric(dwish_log(x, a$df, a$scale))
}

mvn_decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dmnorm") {
    pr <- mvn_prior(cm, k, values)
    x <- if (!is.null(pr$free)) row_values(cm, k, values)
    out <- t(vapply(seq_len(d$n_rows), \(i) {
      if (!is.null(x)) {
        f <- pr$free[i, ]
        L <- chol(mvn_prec_of(pr, i)[f, f, drop = FALSE])
        x[i, f] <- pr$mean[i, f] + backsolve(L, stats::rnorm(sum(f)))
        return(x[i, ])
      }
      L <- chol(mvn_prec_of(pr, i))
      pr$mean[i, ] + backsolve(L, stats::rnorm(ncol(pr$mean)))
    }, numeric(ncol(pr$mean))))
    return(as.numeric(t(matrix(out, nrow = d$n_rows))))
  }
  a <- mat_prior(cm, k, values)
  x <- if (d$dist == "dinvwish") rinvwish(a$df, a$scale) else stats::rWishart(1, a$df, a$scale)[, , 1]
  as.numeric(x)
}

mvn_initial <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dmnorm") return(as.numeric(t(mvn_prior(cm, k, values)$mean)))
  a <- mat_prior(cm, k, values)
  p <- nrow(a$scale)
  x <- if (d$dist == "dinvwish") a$scale / max(a$df - p - 1, 1) else a$df * a$scale
  as.numeric(x)
}

# ---- Planning --------------------------------------------------------------------

# Element indices, units (rows of the dmnorm) × dimensions
unit_elems <- function(cm, k) do.call(rbind, cm$row_elems[[k]])

# The child declarations that read v (except skip), and which unit each row reads. unit_of: the unit of every element
# of v (the row of a matrix, usually a person). One row of data can read only one unit
unit_children <- function(cm, v, unit_of, skip = integer()) {
  ir <- cm$ir
  reads <- var_reads(cm, v)
  decl <- ir$row_decl[reads$row]
  lapply(setdiff(sort(unique(decl)), skip), \(k) {
    d <- ir$decls[[k]]
    sub <- reads[decl == k, ]
    units <- tapply(unit_of[sub$elem], sub$row, unique, simplify = FALSE)
    if (any(lengths(units) != 1)) {
      stop(sprintf("jaba: a row of `%s` reads elements of `%s` from different rows (persons)", d$target, v), call. = FALSE)
    }
    unit <- rep(NA_integer_, d$n_rows)
    unit[as.integer(names(units)) - ir$gid0[k]] <- unlist(units)
    list(decl = k, target = d$target, var = v, elem = unit, unit = unit, type = cm$families[[k]]$type)
  })
}

mvn_children <- function(cm, v, prior_decl) {
  U <- unit_elems(cm, prior_decl)
  # A wholly fixed row is not a unit (NA); the rows that read it have nothing to do with this block
  unit_of <- rep(NA_integer_, length(cm$values[[v]]))
  unit_of[as.vector(U)] <- as.vector(row(U))
  unit_children(cm, v, unit_of)
}

# c0 and c (rows × D) of each row: set v to 0, then set it to 1 one dimension at a time (affine_step() when the unit is
# very large)
mvn_coef <- function(cm, b, child, values) {
  fam <- cm$families[[child$decl]]
  U <- b$unit_elems
  t <- affine_step(b, values)
  values[[b$var]][] <- 0
  c0 <- eval_decl(cm, child$decl, fam$eta, values)
  C <- sapply(seq_len(ncol(U)), \(j) {
    vj <- values
    vj[[b$var]][U[, j]] <- t
    (eval_decl(cm, child$decl, fam$eta, vj) - c0) / t
  })
  list(c0 = c0, C = matrix(C, nrow = length(c0)))
}

is_mvn_affine <- function(cm, b, child) {
  fam <- cm$families[[child$decl]]
  if (!fam$type %in% c("logit", "probit", "gauss")) return(FALSE)
  !reads_any(if (fam$type == "gauss") fam$scale else fam$size, b$var) && affine_in(fam$eta, b$var)
}

plan_mvn_block <- function(cm, v, prior_decl) {
  children <- mvn_children(cm, v, prior_decl)
  U <- unit_elems(cm, prior_decl)
  b <- list(var = v, prior_decl = prior_decl, n_elem = length(cm$values[[v]]), unit_elems = U,
    n_units = nrow(U), dim = ncol(U), children = children, update = "mvnormal", support = c(-Inf, Inf))
  ok <- all(vapply(children, \(ch) is_mvn_affine(cm, b, ch), logical(1)))
  if (!ok) {
    # A child declaration does not have a conjugate form (ordinal responses, partial credit and so on): Gibbs does MH one
    # dimension at a time on the vector of each unit (like the unit blocks of plan_unit_block()); ECM still integrates on the
    # product grid (the fast path of R/affine.R checks affinity itself)
    # Elements of wholly fixed rows are never proposed, so it does not matter in which unit they are put
    unit <- rep(1L, b$n_elem)
    unit[as.vector(U)] <- as.vector(row(U))
    pos <- integer(b$n_elem)
    pos[as.vector(U)] <- as.vector(col(U))
    b$conjugate <- FALSE
    b$unit <- unit
    b$n_unit <- nrow(U)
    b$pos <- pos
    b$children <- lapply(children, \(ch) {
      ch$unit_row <- ch$unit
      ch
    })
  }
  b
}

# Covariance (precision) matrix: every declaration that reads it is dmnorm(cov = v) (or prec = v), and the mean does not
# contain v
plan_mat_block <- function(cm, v, prior_decl) {
  ir <- cm$ir
  dist <- ir$decls[[prior_decl]]$dist
  arg <- if (dist == "dinvwish") "cov" else "prec"
  decls <- sort(unique(ir$row_decl[var_reads(cm, v)$row]))
  decls <- setdiff(decls, prior_decl)
  fail <- function() {
    stop(sprintf("jaba: `%s` has a %s prior; every declaration that reads it must be multi_normal(%s = %s)",
      v, if (dist == "dinvwish") "inverse Wishart" else "Wishart", arg, v), call. = FALSE)
  }
  children <- lapply(decls, \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dmnorm") fail()
    args <- jaba.graph::ir_dist_args(d)
    if (any(all.vars(args$mean) == v)) fail()
    # jaba.graph writes multi_normal(prec = P) as dmnorm(cov = inverse(P)): compare the precision matrix of the child
    # declaration
    expr <- if (!is.null(args$cov)) args$cov else args$prec
    if (mat_depends_on_row(cm, k, expr)) fail()
    is_cov <- !is.null(args$cov)
    p <- nrow(eval_mat(cm, k, expr, cm$values))
    values <- cm$values
    x <- stats::rWishart(1, p + 2, diag(p))[, , 1]
    values[[v]][] <- x
    m <- eval_mat(cm, k, expr, values)
    implied <- if ((dist == "dinvwish") == is_cov) m else solve(m)
    if (max(abs(implied - x)) > 1e-10 * (1 + max(abs(x)))) fail()
    list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows), type = "mvn")
  })
  list(var = v, prior_decl = prior_decl, n_elem = length(cm$values[[v]]), dim = sqrt(length(cm$values[[v]])),
    children = children, update = if (dist == "dinvwish") "invwishart" else "wishart", support = c(-Inf, Inf))
}

# ---- Gibbs ---------------------------------------------------------------------

# The contribution of a child declaration to the precision (D × D × units) and the linear term (units × D) of each unit.
# h, t: for logit ω, κ - ω c0; for probit 1, z - c0; for normal 1 / s², (y - c0) / s²
# push: an amount added to the right-hand side for each row (laplace_row_slope())
child_mvn_part <- function(cm, b, child, values, aug_k, weight = 1, push = 0) {
  fam <- cm$families[[child$decl]]
  rows <- !is.na(child$unit)
  co <- mvn_coef(cm, b, child, values)
  C <- co$C[rows, , drop = FALSE]
  c0 <- co$c0[rows]
  w <- rep_len(weight, length(rows))[rows]
  if (fam$type == "logit") {
    y <- decl_target(cm, child$decl, values)[rows]
    size <- rep_len(eval_decl(cm, child$decl, fam$size, values), length(rows))[rows]
    omega <- aug_k[rows]
    h <- w * omega
    t <- w * (y - size / 2 - omega * c0)
  } else if (fam$type == "probit") {
    h <- w
    t <- w * (aug_k[rows] - c0)
  } else if (fam$type == "ald") {
    a <- lapply(ald_terms(cm, child$decl, values), `[`, rows)
    v <- aug_k[rows]
    h <- w / (a$k2 * a$sigma * v)
    t <- h * (decl_target(cm, child$decl, values)[rows] - a$shift * v - c0)
  } else {
    resp <- decl_target(cm, child$decl, values)[rows]
    if (fam$log_response) resp <- log(resp)
    s2 <- eval_decl(cm, child$decl, fam$scale, values)[rows]^2
    h <- w / s2
    t <- w * (resp - c0) / s2
  }
  t <- t + rep_len(push, length(rows))[rows]
  unit <- child$unit[rows]
  D <- b$dim
  Q <- array(0, c(D, D, b$n_units))
  for (i in seq_len(D)) for (j in i:D) {
    s <- sum_by(h * C[, i] * C[, j], unit, b$n_units)
    Q[i, j, ] <- s
    Q[j, i, ] <- s
  }
  num <- sapply(seq_len(D), \(j) sum_by(t * C[, j], unit, b$n_units))
  list(Q = Q, num = matrix(num, b$n_units))
}

mvn_conditional <- function(cm, b, values, aug, with_prior = TRUE, part_fun = NULL) {
  D <- b$dim
  Q <- array(0, c(D, D, b$n_units))
  num <- matrix(0, b$n_units, D)
  if (with_prior) {
    pr <- mvn_prior(cm, b$prior_decl, values)
    if (length(pr$prec) == 1 && nrow(pr$mean) == b$n_units) {
      Q[] <- pr$prec[[1]]
      num[] <- pr$mean %*% t(pr$prec[[1]])
    } else {
      for (i in seq_len(b$n_units)) {
        P <- mvn_prec_of(pr, i)
        Q[, , i] <- P
        num[i, ] <- P %*% pr$mean[i, ]
      }
    }
  }
  for (child in b$children) {
    p <- if (is.null(part_fun)) child_mvn_part(cm, b, child, values, aug[[as.character(child$decl)]]) else part_fun(child)
    Q <- Q + p$Q
    num <- num + p$num
  }
  mvn_hold(cm, b, values, list(Q = Q, num = num))
}

# Units with fixed elements: the conditional distribution given them. The rows and columns of the fixed elements are
# replaced by the identity matrix and the mean by the fixed values, so neither drawing nor solving moves them
mvn_hold <- function(cm, b, values, part) {
  free <- mvn_free(cm, b$prior_decl)
  if (is.null(free)) return(part)
  x <- row_values(cm, b$prior_decl, values)
  for (i in which(!apply(free, 1, all))) {
    h <- !free[i, ]
    Q <- matrix(part$Q[, , i], b$dim)
    part$num[i, ] <- part$num[i, ] - Q[, h, drop = FALSE] %*% x[i, h]
    part$num[i, h] <- x[i, h]
    Q[h, ] <- 0
    Q[, h] <- 0
    Q[cbind(which(h), which(h))] <- 1
    part$Q[, , i] <- Q
  }
  part
}

mvn_draw <- function(cm, b, values, aug) {
  part <- mvn_conditional(cm, b, values, aug)
  x <- mvn_draw_units(part$Q, part$num)
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(matrix(x, b$n_units))
  enforce_fixed(cm, values)
}

# Draws N(Q_i^-1 num_i, Q_i^-1) for each unit and returns units × D.
# In the usual case all at once in C++ (rmvn_prec of libjaba, random numbers of R); falls back to the R version when the
# shapes are not right
mvn_draw_units <- function(Q, num) {
  dq <- dim(Q)
  ok <- length(dq) == 3 && dq[1] == dq[2] && dq[1] >= 1 && dq[3] >= 1 && is.matrix(num) &&
    all(dim(num) == dq[c(3, 1)]) && all(is.finite(Q)) && all(is.finite(num))
  if (!ok) return(mvn_draw_units_r(Q, num))
  .mvn_draw_prec(dbl(Q), dbl(num))
}

# R version: the same algorithm with the same order of random numbers (D values of rnorm() per unit)
mvn_draw_units_r <- function(Q, num) {
  D <- ncol(num)
  t(vapply(seq_len(nrow(num)), \(i) {
    L <- chol(Q[, , i])
    mu <- backsolve(L, forwardsolve(t(L), num[i, ]))
    mu + backsolve(L, stats::rnorm(D))
  }, numeric(D)))
}

# Covariance matrix: Σ (x - m)(x - m)' and the count.
# When only a part of a row is free (fix()), the prior is the marginal distribution of the free elements, which is not
# a conjugate form. The other elements are filled in as missing data:
# draw = TRUE draws them from the conditional distribution given the free elements (Gibbs), FALSE uses the conditional
# expectation (the E step of EM). The target of both is the marginal distribution
child_mat_part <- function(cm, b, child, values, weight = 1, draw = FALSE) {
  d <- cm$ir$decls[[child$decl]]
  args <- jaba.graph::ir_dist_args(d)
  x <- row_values(cm, child$decl, values)
  m <- eval_rows_vec(cm, child$decl, args$mean, values)
  r <- x - m
  w <- rep_len(weight, nrow(r))
  extra <- 0
  free <- mvn_free(cm, child$decl)
  if (!is.null(free)) {
    Phi <- mat_value(cm, b$var, values)
    if (b$update == "wishart") Phi <- solve(Phi)
    for (i in which(!apply(free, 1, all))) {
      f <- free[i, ]
      B <- Phi[!f, f, drop = FALSE] %*% solve(Phi[f, f, drop = FALSE])
      V <- Phi[!f, !f, drop = FALSE] - B %*% Phi[f, !f, drop = FALSE]
      r[i, !f] <- B %*% r[i, f]
      if (draw) {
        r[i, !f] <- r[i, !f] + drop(stats::rnorm(sum(!f)) %*% chol(V))
      } else {
        E <- matrix(0, b$dim, b$dim)
        E[!f, !f] <- V
        extra <- extra + w[i] * E
      }
    }
  }
  list(S = crossprod(r * sqrt(w)) + extra, n = sum(w), r = r)
}

mat_conditional <- function(cm, b, values) {
  a <- mat_prior(cm, b$prior_decl, values)
  S <- matrix(0, b$dim, b$dim)
  n <- 0
  # The filled-in residuals (used by cond_check_conditionals())
  fill <- list()
  for (child in b$children) {
    p <- child_mat_part(cm, b, child, values, draw = TRUE)
    S <- S + p$S
    n <- n + p$n
    fill[[as.character(child$decl)]] <- if (!is.null(mvn_free(cm, child$decl))) p$r
  }
  if (b$update == "invwishart") return(list(df = a$df + n, scale = a$scale + S, fill = fill))
  list(df = a$df + n, scale = solve(solve(a$scale) + S), fill = fill)
}

mat_draw <- function(cm, b, values) {
  part <- mat_conditional(cm, b, values)
  x <- if (b$update == "invwishart") rinvwish(part$df, part$scale) else stats::rWishart(1, part$df, part$scale)[, , 1]
  values[[b$var]][] <- x
  values
}

# ---- Unbounded scale: log Cholesky diagonal for symmetric positive definite matrices (SQUAREM, cond_check_ecm()) ----

chol_to_free <- function(x) {
  L <- t(chol(x))
  diag(L) <- log(diag(L))
  L[lower.tri(L, diag = TRUE)]
}

chol_from_free <- function(u, p) {
  L <- matrix(0, p, p)
  L[lower.tri(L, diag = TRUE)] <- u
  diag(L) <- exp(diag(L))
  L %*% t(L)
}


# ---- multi_normal child declarations whose mean reads parameters (joint draw of normal blocks) ----

# The dmnorm declarations that read v (v appears only in the mean)
mvn_mean_children <- function(cm, v) {
  ir <- cm$ir
  decls <- unique(ir$row_decl[var_reads(cm, v)$row])
  out <- list()
  for (k in decls) {
    d <- ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dmnorm" || d$target == v) next
    args <- jaba.graph::ir_dist_args(d)
    cov_expr <- if (!is.null(args$cov)) args$cov else args$prec
    if (v %in% all.vars(cov_expr)) {
      stop(sprintf("jaba: `%s` enters the covariance of a multi_normal(); it is supported only in the mean", v),
        call. = FALSE)
    }
    out[[length(out) + 1]] <- list(decl = k, target = d$target, var = v, type = "mvn")
  }
  out
}

# Mean = c0 + C x: c0 is rows × D, C is rows × D × elements (v set to 0 and to unit vectors)
mvn_mean_coef <- function(cm, v, child, values) {
  x <- values
  values[[v]][] <- 0
  c0 <- mvn_prior(cm, child$decl, values)$mean
  n <- length(values[[v]])
  C <- array(0, c(nrow(c0), ncol(c0), n))
  t <- affine_step(list(var = v, reach = prior_reach(cm, defining_decl(cm, v))), x)
  for (j in seq_len(n)) {
    vj <- values
    vj[[v]][j] <- t
    C[, , j] <- (mvn_prior(cm, child$decl, vj)$mean - c0) / t
  }
  list(c0 = c0, C = C)
}

is_mvn_mean_affine <- function(cm, v, child) {
  da <- jaba.graph::ir_dist_args(cm$ir$decls[[child$decl]])
  !reads_any(da$cov %||% da$prec, v) && affine_in(da$mean, v)
}

# The contribution of one multi_normal child declaration to a normal block: Q += sum C_i' P_i C_i,
# num += sum C_i' P_i (z_i - c0_i).
# z: the values of each row of the child declaration (rows × D); weight: the weight of each row (the node weights of ECM)
mvn_mean_part <- function(cm, b, child, values, z = row_values(cm, child$decl, values), weight = 1) {
  co <- mvn_mean_coef(cm, b$var, child, values)
  pr <- mvn_prior(cm, child$decl, values)
  n <- b$n_elem
  Q <- matrix(0, n, n)
  num <- numeric(n)
  w <- rep_len(weight, nrow(z))
  for (i in seq_len(nrow(z))) {
    if (w[i] == 0) next
    Ci <- matrix(co$C[i, , ], ncol = n)
    P <- mvn_prec_of(pr, i)
    PC <- P %*% Ci
    Q <- Q + w[i] * crossprod(Ci, PC)
    num <- num + w[i] * as.vector(crossprod(PC, z[i, ] - co$c0[i, ]))
  }
  list(Q = Q, num = num)
}
