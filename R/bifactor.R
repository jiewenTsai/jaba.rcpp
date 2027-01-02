# ---- Dimension reduction for bifactor (Gibbons and Hedeker 1992; Cai, Yang and Hansen 2011) ------
#
# Two quadrature() variables: the general factor g (one per person) and the specific factor s (one per person
# and group, N x S), both with constant normal priors.
# Each row reads g[person] and s[person, group]. The units are the elements of s (person, group) and the nodes
# are the two-dimensional grid (q, r) of (g, s), so the existing two-dimensional integration core (affine fast
# path, set_node()) is used as it is. The marginal likelihood of person p is
#   L_p = sum_q W_q prod_s L_ps(q), L_ps(q) = sum_r W_r exp(l_ps(q, r)),
# where l_ps(q, r) is the sum of the log-likelihoods of the rows of unit (p, s) at node (q, r). The cost is
# N S Q^2, not N Q^(1+S).
# The posterior weight of unit (p, s) at node (q, r) is the joint posterior probability of (g_p, s_ps):
#   w = exp(W_q + W_r + l_ps(q, r) + sum_{s' != s} log L_ps'(q) - log L_p)
#     = exp(W_q + A_p(q) - log L_p) * exp(W_r + l_ps(q, r) - log L_ps(q)), A_p(q) = sum_s log L_ps(q).
# The weights of each unit sum to 1, and after summing over r they do not depend on s (the posterior
# distribution of g is the same for every group), so the CM steps use weights[unit, node] as usual

# The reduction needs constant priors. Rule: when exactly two normal variables are integrated and they have different numbers
# of elements, x[i] ~ normal(m, s) with an m or s that is not a number becomes x[i] ~ normal(0, 1), and every line that reads
# x[i] reads m + s * x[i] instead. Testlets (an sd for each column of an N x S matrix) and persons in schools (the mean of one
# variable is the other) then have the shape of a bifactor. The likelihood is the same function of the parameters.
# Two variables with the same number of elements keep their form: the joint grid takes it, and m and s have steps in closed
# form there. In the fit, x is the standard normal variable; so a variable with values given on its own scale (`given`: fix(),
# ordered(), starting values) keeps its form too. `code` has no `<-` lines left
standard_latents <- function(code, latent, given, data) {
  stmts <- as.list(code)[-1]
  lines <- lapply(stmts, unloop)
  at <- match(latent$quadrature, vapply(lines, \(u) lhs_name(u$stmt[[2]]), ""))
  if (length(at) != 2 || length(latent$sum) > 0 || any(latent$quadrature %in% given)) return(code)
  prior <- lapply(lines[at], \(u) u$stmt[[3]])
  size <- vapply(lines[at], \(u) prod(vapply(u$ranges, \(r) length(eval(r, data, baseenv())), 1)), 1)
  if (size[1] == size[2] || !all(vapply(prior, \(p) identical(p[[1]], as.name("dnorm")), NA))) return(code)
  # A variable comes before the one whose prior reads it
  if (latent$quadrature[2] %in% all.vars(prior[[1]])) at <- rev(at)
  out <- unlist(lapply(at, \(k) {
    x <- lines[[k]]$stmt[[2]]
    p <- lines[[k]]$stmt[[3]]
    if (length(all.vars(p)) == 0) return(stmts[k])
    lapply(list(call("~", x, quote(dnorm(mean = 0, sd = 1))), call("<-", x, call("+", p$mean, call("*", p$sd, x)))), \(s) {
      for (j in rev(seq_along(lines[[k]]$vars))) s <- call("for", as.name(lines[[k]]$vars[j]), lines[[k]]$ranges[[j]], s)
      s
    })
  }))
  inline_determ(as.call(c(as.name("{"), out, stmts[-at])), data)
}

# Recognises the shape of a bifactor; if it is not one, returns NULL and leaves it to the general joint
# integration
bifactor_shape <- function(cm, plan, latent) {
  n <- vapply(latent, \(v) plan[[v]]$n_elem, numeric(1))
  if (any(vapply(latent, \(v) !plan[[v]]$update %in% c("normal", "mh") || !is.null(plan[[v]]$unit) ||
    length(plan[[v]]$mvn_children) > 0, logical(1))) || n[1] == n[2]) {
    return(NULL)
  }
  gen <- latent[which.min(n)]
  spec <- latent[which.max(n)]
  for (v in latent) {
    if (!constant_normal_prior(cm, plan[[v]])) return(NULL)
  }
  # Every declaration that reads s also reads g, and the g element in the same row is the person of that s element
  person <- rep(NA_integer_, plan[[spec]]$n_elem)
  kids_s <- plan[[spec]]$children
  kids_g <- plan[[gen]]$children
  decls <- vapply(kids_s, `[[`, integer(1), "decl")
  if (!setequal(decls, vapply(kids_g, `[[`, integer(1), "decl"))) return(NULL)
  for (ch in kids_s) {
    cg <- Filter(\(c) c$decl == ch$decl, kids_g)[[1]]
    if (isTRUE(ch$dynamic) || isTRUE(cg$dynamic)) return(NULL)
    if (anyNA(ch$elem) || anyNA(cg$elem)) return(NULL)
    pairs <- unique(cbind(ch$elem, cg$elem))
    if (anyDuplicated(pairs[, 1])) return(NULL)
    old <- person[pairs[, 1]]
    if (any(!is.na(old) & old != pairs[, 2])) return(NULL)
    person[pairs[, 1]] <- pairs[, 2]
  }
  if (anyNA(person)) return(NULL)
  list(gen = gen, spec = spec, person = person, n_person = plan[[gen]]$n_elem,
    priors = c(plan[[gen]]$prior_decl, plan[[spec]]$prior_decl), decls = decls)
}

bifactor_setup <- function(cm, plan, bf, setup, n_nodes) {
  setup$kinks <- has_kinks(cm, bf$decls, c(bf$gen, bf$spec))
  nn <- node_counts(n_nodes, stats::setNames(c(21L, 21L), c(bf$gen, bf$spec)), model_points(cm, c(bf$gen, bf$spec)))
  setup$n_nodes <- nn$n
  setup$n_nodes_user <- nn$user
  setup$n_nodes_base <- nn$base
  gh <- lapply(nn$n, gauss_hermite)
  Q <- lengths(lapply(gh, `[[`, "nodes"))
  n_units <- length(bf$person)
  # The arrays of weights and nodes are units x number of nodes (product of the node numbers of the two variables)
  ecm_memory_check(cm, n_units, prod(Q), 2, bf$decls)
  ag <- decl_args(cm, plan[[bf$gen]]$prior_decl, cm$values)
  as <- decl_args(cm, plan[[bf$spec]]$prior_decl, cm$values)
  # The order of the nodes is that of expand.grid(g, s): node k = q + (r - 1) Q[1]
  grid_z <- as.matrix(expand.grid(gh[[1]]$nodes, gh[[2]]$nodes))
  nodes <- cbind(ag$mean[1] + ag$sd[1] * grid_z[, 1], as$mean[1] + as$sd[1] * grid_z[, 2])
  setup$latent <- c(bf$gen, bf$spec)
  setup$parts <- list(
    list(var = bf$gen, cols = 1L, unit_elems = matrix(bf$person), discrete = FALSE, block = plan[[bf$gen]]),
    list(var = bf$spec, cols = 2L, unit_elems = matrix(seq_len(n_units)), discrete = FALSE, block = plan[[bf$spec]]))
  names(setup$parts) <- setup$latent
  setup$n_units <- n_units
  row_unit <- list()
  for (ch in plan[[bf$spec]]$children) row_unit[[as.character(ch$decl)]] <- ch$elem
  setup$row_unit <- row_unit
  setup$prior_list <- list()
  setup$latent_children <- lapply(bf$decls, \(k) list(decl = k, elem = row_unit[[as.character(k)]]))
  setup$latent_decls <- bf$decls
  setup$weighted_decls <- bf$decls
  setup$grid_z <- grid_z
  setup$nodes <- nodes
  setup$disc_cols <- integer()
  setup$cont_cols <- 1:2
  setup$prior_varies <- FALSE
  setup$log_prior_nodes <- NULL
  setup$bifactor <- list(Q = Q, logw = lapply(gh, \(g) log(g$weights)), person = bf$person, n_person = bf$n_person)
  setup$params <- setdiff(cm$est_vars, setup$latent)
  setup
}

# l: log-likelihood by units x nodes, where the nodes are the Q[1] of g times the Q[2] of s. Returns the
# marginal objective and the weights by units x nodes
bifactor_reduce <- function(setup, l, other, person_only = FALSE) {
  bf <- setup$bifactor
  Qg <- bf$Q[1]
  Qs <- bf$Q[2]
  n <- nrow(l)
  lse_cols <- row_logsumexp
  # log L_ps(q): logsumexp over r. l[, q + (r - 1) Qg]
  L <- array(l, c(n, Qg, Qs))
  Lps <- matrix(0, n, Qg)
  for (q in seq_len(Qg)) Lps[, q] <- lse_cols(sweep(matrix(L[, q, ], n), 2, bf$logw[[2]], "+"))
  A <- rowsum(Lps, bf$person, reorder = TRUE)
  A <- A[match(seq_len(bf$n_person), as.integer(rownames(A))), , drop = FALSE]
  A[is.na(A)] <- 0
  Lp <- lse_cols(sweep(A, 2, bf$logw[[1]], "+"))
  if (person_only) return(Lp)
  p <- bf$person
  # Weights: exp(W_q + A_p(q) - log L_p) * exp(W_r + l(q, r) - log L_ps(q))
  outer_q <- exp(sweep(A[p, , drop = FALSE], 2, bf$logw[[1]], "+") - Lp[p])
  w <- array(0, c(n, Qg, Qs))
  for (r in seq_len(Qs)) w[, , r] <- outer_q * exp(L[, , r] + bf$logw[[2]][r] - Lps)
  # A unit that is impossible at all nodes (Lps = -Inf): its weights are NaN, set to 0
  w[is.nan(w)] <- 0
  list(value = sum(Lp) + other, weights = matrix(w, n, Qg * Qs))
}
