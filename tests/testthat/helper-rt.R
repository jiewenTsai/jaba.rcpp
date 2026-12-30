# 作答時間的模型：inst/examples/rt_models.R 的五個，theta 與 zeta 標成 quadrature()
rt_example <- function(name) {
  code <- parse(system.file("examples", "rt_models.R", package = "jaba.rcpp"))
  made <- Filter(\(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(name)), as.list(code))
  marked_rt(eval(made[[1]][[3]], list(jaba_model = jaba.graph::jaba_model)))
}

marked_rt <- function(model) {
  latent <- intersect(c("theta", "zeta"), all.vars(model$expr))
  do.call(jaba.graph::dsl_set_inference, c(list(model), stats::setNames(as.list(rep("quadrature", length(latent))), latent)))
}

# 換掉其中一行，例如 v ~ inv_gamma(2, 0.1)
with_line <- function(model, line) {
  hit <- vapply(as.list(model$expr), \(e) is.call(e) && identical(e[[2]], line[[2]]), NA)
  stopifnot(sum(hit) == 1)
  model$expr[[which(hit)]] <- line
  model
}

# 每人答每題的索引，時間有自己的一份（和 jaba_data() 的名稱相同）
rt_index <- function(N, J) {
  p <- rep(seq_len(N), times = J)
  i <- rep(seq_len(J), each = N)
  list(N = N, J = J, person = p, item = i, person_t = p, item_t = i)
}

# 由模型、設計與真值產生資料。設計裡沒有的反應補上長度
sim_data <- function(model, design, at = list()) {
  n <- length(design$person)
  for (v in c("y", "lt")) if (is.null(design[[v]])) design[[v]] <- rep(NA, n)
  simulate(jaba.graph::jaba_graph(model, design), at = at)[[1]]
}
