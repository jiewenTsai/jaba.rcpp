# 時間與記憶體基準。一個案例跑一個 Rscript，用 /usr/bin/time -l 量整個行程的最大常駐記憶體：
#   bench/run.sh <lib 路徑> <輸出 tsv>
# 這個腳本印一列：案例、秒數、R 堆積的最大用量（MB，gc 的 max used）、迭代或抽樣次數、目標值
args <- commandArgs(TRUE)
case <- args[1]
suppressPackageStartupMessages({
  library(jaba.graph)
  library(jaba.rcpp)
})
source(file.path(args[2], "tests", "testthat", "helper-models.R"))

run <- function(expr) {
  invisible(gc(reset = TRUE))
  t <- system.time(out <- eval.parent(substitute(expr)))[["elapsed"]]
  g <- gc()
  list(out = out, sec = t, mb = sum(g[, ncol(g)]))
}

m_rasch <- jaba.graph::jaba_model({
  b ~ normal(0, 3, dim = J) |> fix(fixb)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
m_pcm_cml <- jaba.graph::jaba_model({
  d ~ normal(0, 3, dim = c(J, L)) |> fix(fixd)
  theta ~ normal(0, 1, dim = N)
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})
sim_rasch <- function(N, J) {
  set.seed(3)
  y <- as.integer(stats::runif(N * J) < stats::plogis(rep(stats::rnorm(N), J) - rep(seq(-1.5, 1.5, length.out = J), each = N)))
  list(y = y, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), N = N, J = J, fixb = c(0, rep(NA, J - 1)))
}
# helper-models.R 的模型已經標好要積分掉的變數；抽樣器用的這一份沒有標
m_2pl <- jaba.graph::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
poly_start <- function(which, d) {
  switch(which, nrm = list(sl = matrix(0:(d$K - 1) * 0.7, d$J, d$K, byrow = TRUE)), tppcm = list(a = matrix(1, d$J, d$K - 1)))
}

res <- switch(case,
  load = run(NULL),
  ecm_2pl = {
    g <- jaba_graph(model_2pl, sim_2pl(N = 1000, J = 20))
    r <- run(fit(g, ecm("ml", control = list(tol = 1e-8))))
    r$n <- r$out$iterations; r$obj <- utils::tail(r$out$objective, 1); r
  },
  gibbs_2pl = {
    g <- jaba_graph(m_2pl, sim_2pl(N = 1000, J = 20))
    set.seed(1)
    r <- run(fit(g, gibbs(draws = 2000, warmup = 500, chains = 1)))
    r$n <- 2500; r$obj <- NA; r
  },
  ecm_pcm = , ecm_gpcm = , ecm_grm = , ecm_nrm = , ecm_tppcm = {
    w <- sub("ecm_", "", case)
    d <- sim_poly(N = 500, J = 5, type = if (w == "nrm") "tppcm" else w)
    g <- jaba_graph(get(paste0("model_", w)), d)
    r <- run(fit(g, ecm("ml", quadrature(21), start = poly_start(w, d), control = list(tol = 1e-8))))
    r$n <- r$out$iterations; r$obj <- utils::tail(r$out$objective, 1); r
  },
  cml_rasch = {
    g <- jaba_graph(m_rasch, sim_rasch(N = 2000, J = 30)) |> condition_out(theta)
    r <- run(fit(g, ecm("ml")))
    r$n <- r$out$iterations; r$obj <- r$out$objective; r
  },
  bcml_pcm = {
    d <- sim_poly(N = 500, J = 5, type = "pcm")
    d$fixd <- matrix(NA, d$J, d$L); d$fixd[1, 1] <- 0
    g <- jaba_graph(m_pcm_cml, d) |> condition_out(theta)
    set.seed(1)
    r <- run(fit(g, gibbs(draws = 2000, warmup = 500, chains = 1)))
    r$n <- 2500; r$obj <- NA; r
  },
  stop("unknown case ", case))
cat(sprintf("%s\t%.2f\t%.1f\t%s\t%s\n", case, res$sec, res$mb, res$n %||% NA, format(res$obj %||% NA, digits = 12)))
