# Integrated variables that are exactly normal given the other integrated variables (speed in response time models) ------
#
# The condition: every row that reads it (the prior included) is normal, its mean is affine in all integrated
# variables, and its standard deviation does not read an integrated variable.
# The adaptive grid then puts it last: the scale matrix is lower triangular, the nodes lie exactly on the conditional
# mean and the conditional standard deviation, and 3 nodes give the exact integral (2 are enough for the log marginal
# likelihood, the standard errors need 3). cond_ecm(analytic = FALSE) does not use this rule

# Which one-dimensional normal integrated variables are normal given the parameters and the other integrated
# variables, with a mean that is a linear function of the other integrated variables and a constant variance:
# every row that reads it (the prior included) is normal, its mean is affine in all integrated variables, and its
# standard deviation does not read an integrated variable. decls holds all child declarations and priors
normal_given_rest <- function(cm, parts, decls) {
  latent <- names(parts)
  scalar <- vapply(parts, \(p) !p$discrete && p$block$update %in% c("normal", "mh") && ncol(p$unit_elems) == 1, logical(1))
  linear <- function(k) {
    d <- cm$ir$decls[[k]]
    fam <- cm$families[[k]]
    if (d$truncated || !identical(fam$type, "gauss") || isTRUE(fam$log_response) || any(latent %in% all.vars(fam$scale))) return(FALSE)
    if (!all(expr_call_heads(fam$eta) %in% std_ast_funs)) return(FALSE)
    all(vapply(intersect(latent, all.vars(fam$eta)), \(v) {
      lf <- jaba.graph::ir_linear_form(fam$eta, v, env = cm$input_env)
      lf$ok && lf$single_elem && !any(latent %in% all.vars(lf$c1))
    }, logical(1)))
  }
  reads <- function(k, v) cm$ir$decls[[k]]$target == v || v %in% all.vars(cm$ir$decls[[k]]$rhs)
  Filter(\(v) all(vapply(Filter(\(k) reads(k, v), decls), \(k) linear(k) &&
    all(scalar[vapply(latent, \(w) reads(k, w), logical(1))]), logical(1))), latent[scalar])
}
