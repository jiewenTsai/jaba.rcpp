# Time and memory of usual models at three sizes, each in its own R process.
#
#   Rscript bench/speed.R                     the installed jaba
#   Rscript bench/speed.R <lib1> <lib2>       two libraries side by side (each goes in front of R_LIBS)
#   Rscript bench/speed.R sizes=200,800 kinds=2pl,classes ...   other numbers of persons, some of the models
#
# seconds: graph (jaba_graph()), ecm (fit() with ecm()), gibbs (fit() with gibbs(): 100 draws after 50, one chain)
# mb: peak memory of the whole process (needs /usr/bin/time; NA without it)
# The last column says whether the libraries give the same estimates, objective and draws.

sizes <- c(250, 1000, 4000)
kinds <- c("2pl", "2pl_joint", "gpcm", "growth", "classes")
J <- 20

make_case <- function(kind, n) {
  set.seed(20261227)
  if (kind == "growth") {
    g <- rep(seq_len(n), each = 5)
    t <- rep(0:4, n)
    y <- 1 + rnorm(n)[g] + (0.5 + rnorm(n, 0, 0.4)[g]) * t + rnorm(5 * n)
    spec <- jaba.graph::jaba_model({
      b0 ~ normal(0, 10)
      b1 ~ normal(0, 10)
      s0 ~ half_normal(2)
      s1 ~ half_normal(2)
      e ~ half_normal(2)
      u0 ~ normal(0, s0, dim = G)
      u1 ~ normal(0, s1, dim = G)
      y ~ normal(b0 + u0[g] + (b1 + u1[g]) * t, e, observed = TRUE)
    })
    return(list(spec = spec, data = list(y = y, g = g, t = t, G = n), out = c("u0", "u1")))
  }
  id <- rep(seq_len(n), J)
  item <- rep(seq_len(J), each = n)
  d <- list(id = id, item = item, N = n, J = J)
  a <- exp(rnorm(J, 0, 0.3))
  b <- rnorm(J)
  eta <- a[item] * (rnorm(n)[id] - b[item])
  u <- runif(n * J)
  if (kind == "gpcm") {
    p <- cbind(1, exp(eta + 0.5), exp(2 * eta))
    p <- p / rowSums(p)
    d$y <- 1L + (u > p[, 1]) + (u > p[, 1] + p[, 2])
    spec <- jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      d ~ normal(0, 3, dim = c(J, 2))
      th ~ normal(0, 1, dim = N)
      y ~ partial_credit(th[id], d[item, ], disc = a[item], observed = TRUE)
    })
  } else if (kind == "classes") {
    z <- sample(1:2, n, TRUE, c(0.4, 0.6))
    pr <- cbind(runif(J, 0.1, 0.4), runif(J, 0.6, 0.9))
    d$y <- as.integer(u < pr[cbind(item, z[id])])
    spec <- jaba.graph::jaba_model({
      w ~ dirichlet(c(1, 1))
      p ~ beta(1, 1, dim = c(J, 2))
      z ~ categorical(w, dim = N)
      y ~ bernoulli(p[item, z[id]], observed = TRUE)
    })
  } else if (kind == "2pl_joint") {
    d$y <- as.integer(u < plogis(eta))
    spec <- jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 3, dim = J)
      th ~ normal(0, 1, dim = N)
      y ~ bernoulli(logit = a[item] * (th[id] - b[item]), observed = TRUE)
    })
  } else {
    d$y <- as.integer(u < plogis(eta))
    spec <- jaba.graph::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 3, dim = J)
      th ~ normal(0, 1, dim = N)
      y ~ bernoulli(logit = a[item] * (th[id] - b[item]), observed = TRUE)
    })
  }
  list(spec = spec, data = d, out = switch(kind, classes = "z", "2pl_joint" = NULL, "th"))
}

run_case <- function(kind, n, file) {
  suppressPackageStartupMessages({
    library(jaba.graph)
    library(jaba.rcpp)
  })
  x <- make_case(kind, n)
  quiet <- function(e) suppressWarnings(suppressMessages(e))
  sec <- c(
    graph = system.time(g <- quiet(jaba_graph(x$spec, x$data)))[[3]],
    ecm = {
      # 2pl_joint maximises the persons too, so fit() asks first
      m <- if (is.null(x$out)) profile_out(g, th) else do.call(integrate_out, c(list(g), lapply(x$out, as.name)))
      system.time(f <- quiet(fit(m, ecm())))[[3]]
    },
    gibbs = {
      set.seed(1)
      system.time(s <- quiet(fit(g, gibbs(draws = 100, warmup = 50, chains = 1))))[[3]]
    })
  saveRDS(list(sec = sec, value = list(f$values, f$objective, s$draws)), file)
}

# One case in a new R process, with `lib` first in the search path
measure <- function(script, kind, n, lib) {
  out <- tempfile(fileext = ".rds")
  err <- tempfile()
  cmd <- c(shQuote(file.path(R.home("bin"), "Rscript")), shQuote(script), "case", kind, n, shQuote(out))
  timer <- file.exists("/usr/bin/time")
  mac <- Sys.info()[["sysname"]] == "Darwin"
  if (timer) cmd <- c("/usr/bin/time", if (mac) "-l" else "-v", cmd)
  libs <- Sys.getenv("R_LIBS")
  on.exit(Sys.setenv(R_LIBS = libs))
  if (nzchar(lib)) Sys.setenv(R_LIBS = paste(c(lib, libs), collapse = .Platform$path.sep))
  status <- system2(cmd[1], cmd[-1], stdout = FALSE, stderr = err)
  if (status != 0) stop(kind, " with n = ", n, " failed:\n", paste(readLines(err), collapse = "\n"))
  peak <- grep("maximum resident set size", readLines(err), ignore.case = TRUE, value = TRUE)
  mb <- if (length(peak) == 1) as.numeric(gsub("[^0-9]", "", peak)) / if (mac) 2^20 else 2^10 else NA
  c(readRDS(out), list(mb = mb))
}

args <- commandArgs(TRUE)
is_kind <- startsWith(args, "kinds=")
if (any(is_kind)) kinds <- strsplit(sub("kinds=", "", args[is_kind][1]), ",")[[1]]
args <- args[!is_kind]
if (identical(args[1], "case")) {
  run_case(args[2], as.integer(args[3]), args[4])
} else {
  script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
  is_size <- startsWith(args, "sizes=")
  if (any(is_size)) sizes <- as.integer(strsplit(sub("sizes=", "", args[is_size][1]), ",")[[1]])
  libs <- args[!is_size]
  if (length(libs) == 0) libs <- ""
  for (kind in kinds) for (n in sizes) {
    res <- lapply(libs, \(lib) measure(script, kind, n, lib))
    for (i in seq_along(libs)) {
      s <- res[[i]]$sec
      same <- if (i == 1) "" else if (identical(res[[i]]$value, res[[1]]$value)) "identical" else "DIFFERENT"
      cat(sprintf("%-9s n = %5d  graph %6.2f  ecm %6.2f  gibbs %6.2f s  %6.0f MB  %s  %s\n", kind, n, s[["graph"]],
        s[["ecm"]], s[["gibbs"]], res[[i]]$mb, libs[i], same))
    }
  }
}
