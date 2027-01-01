# The result of fit(g, ecm("ml")) goes directly to sandwich and strucchange: compared with the scores, statistics and
# p-values stored from birtRcpp

# birt_model() has already marked theta and zeta to be integrated out
ml_graph_fit <- function(w) {
  g <- jaba.graph::jaba_graph(birt_model(w), birt_data(w))
  suppressMessages(jaba.graph::fit(g, ecm("ml", control = list(tol = 1e-10))))
}

test_that("sctest() on a fit of a graph gives the stored statistics and p-values", {
  skip_if_not_installed("strucchange")
  skip_if_not_installed("sandwich")
  ref <- birt_ref("tests")
  kinds <- c(DM = "DM", CvM = "CvM", maxLM = "maxLM", LM = "LMuo")
  for (w in c("null", "cross")) {
    f <- ml_graph_fit(w)
    expect_s3_class(f, "jaba_graph_fit")
    S <- sandwich::estfun(f)
    expect_lt(max(abs(S - ref$estfun[[w]])), 1e-3, label = w)
    d <- birt_data(w)
    time <- as.numeric(rowsum(d$lt, d$person))
    group <- factor(rep(1:2, 100))
    for (which in c("accuracy", "rt")) for (test in names(kinds)) {
      parm <- grep(if (which == "accuracy") "^(a|b)\\[" else "^(lam|s2|rho)\\[", colnames(S))
      x <- strucchange::sctest(f, order.by = if (test == "LM") group else time, functional = kinds[[test]], sandwich = FALSE, parm = parm)
      key <- paste(w, which, test, "full", sep = "_")
      expect_lt(abs(x$statistic - ref$score[[key]]$statistic), 1e-3, label = key)
      expect_lt(abs(x$p.value - ref$score[[key]]$p.value), 1e-3, label = key)
    }
  }
})

test_that("with ties, an ordered moderator gives a result that does not depend on the order of the persons", {
  skip_if_not_installed("strucchange")
  f <- ml_graph_fit("null")
  set.seed(1)
  z <- sample(1:5, 200, TRUE)
  x <- strucchange::sctest(f, order.by = ordered(z), functional = "WDMo", sandwich = FALSE)
  o <- sample(200)
  y <- strucchange::sctest(f, order.by = ordered(z[o]), functional = "WDMo", sandwich = FALSE, scores = \(f) sandwich::estfun(f)[o, ])
  expect_equal(unname(x$statistic), unname(y$statistic), tolerance = 1e-8)
})

test_that("a posterior mode is refused, with the call to run", {
  skip_if_not_installed("sandwich")
  g <- jaba.graph::jaba_graph(birt_model("irt"), birt_data("irt"))
  f <- suppressMessages(jaba.graph::fit(g, ecm()))
  expect_error(sandwich::estfun(f), "needs the maximum of the likelihood.*objective = \"ml\"")
})
