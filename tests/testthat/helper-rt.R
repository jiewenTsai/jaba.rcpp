# Response time models: the five in inst/examples/rt_models.R, with theta and zeta marked quadrature()
rt_example <- function(name) {
  code <- parse(system.file("examples", "rt_models.R", package = "jaba.rcpp"))
  made <- Filter(\(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name)), as.list(code))
  marked_rt(eval(made[[1]][[3]], list(jaba_model = jaba.graph::jaba_model)))
}

marked_rt <- function(model) {
  latent <- intersect(c("theta", "zeta"), all.vars(model$expr))
  do.call(jaba.graph::dsl_set_inference, c(list(model), stats::setNames(as.list(rep("quadrature", length(latent))), latent)))
}

# Replaces one of the lines, for example v ~ inv_gamma(2, 0.1)
with_line <- function(model, line) {
  hit <- vapply(as.list(model$expr), \(e) is.call(e) && identical(e[[2]], line[[2]]), NA)
  stopifnot(sum(hit) == 1)
  model$expr[[which(hit)]] <- line
  model
}

# Index for every person answering every item; the times have their own copy (same names as jaba_data())
rt_index <- function(N, J) {
  p <- rep(seq_len(N), times = J)
  i <- rep(seq_len(J), each = N)
  list(N = N, J = J, person = p, item = i, person_t = p, item_t = i)
}

# Generates data from a model, a design and true values. Responses that are not in the design get their length filled in
sim_data <- function(model, design, at = list()) {
  n <- length(design$person)
  for (v in c("y", "lt")) if (is.null(design[[v]])) design[[v]] <- rep(NA, n)
  simulate(jaba.graph::jaba_graph(model, design), at = at)[[1]]
}
