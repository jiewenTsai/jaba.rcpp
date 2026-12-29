# 概似比檢定的表

test_that("anova() reproduces the table of birtRcpp for the null and the cross model", {
  ref <- birt_ref("tests")$anova
  fit <- function(w, r) {
    cm <- cond_model(birt_model(w), birt_data("null"))
    init <- cm$values
    v <- birt_values(r, cm)
    init[names(v)] <- v
    cond_ecm(cm, prior = "ml", n_nodes = c(theta = 21, zeta = 3), init = init)
  }
  null <- fit("null", birt_ref("ecm")$null_2pl_free)
  cross <- fit("cross", ref$cross_on_null)
  x <- anova(cross, null)
  expect_s3_class(x, c("anova", "data.frame"), exact = TRUE)
  expect_equal(rownames(x), c("null", "cross"))
  expect_named(x, c("npar", "logLik", "AIC", "BIC", "Chisq", "Df", "Pr(>Chisq)"))
  expect_equal(x$npar, c(26, 31))
  expect_equal(as.matrix(x), as.matrix(ref$table), tolerance = 1e-4, ignore_attr = TRUE)
  expect_output(print(x), "Pr\\(>Chisq\\)")
})

test_that("anova() equals that of glm()", {
  set.seed(2)
  d <- list(x = rnorm(80), z = rnorm(80))
  d$y <- rbinom(80, 1, plogis(0.5 * d$x))
  m0 <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    y ~ bernoulli(logit = a, observed = TRUE)
  })
  m1 <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    b ~ normal(0, 10)
    y ~ bernoulli(logit = a + b * x, observed = TRUE)
  })
  m2 <- jaba.graph::jaba_model({
    a ~ normal(0, 10)
    b ~ normal(0, 10)
    g ~ normal(0, 10)
    y ~ bernoulli(logit = a + b * x + g * z, observed = TRUE)
  })
  f0 <- cond_ecm(cond_model(m0, d["y"]), prior = "ml", tol = 1e-12)
  f1 <- cond_ecm(cond_model(m1, d[c("y", "x")]), prior = "ml", tol = 1e-12)
  f2 <- cond_ecm(cond_model(m2, d), prior = "ml", tol = 1e-12)
  g <- lapply(list(y ~ 1, y ~ x, y ~ x + z), glm, family = binomial, data = d)
  ref <- anova(g[[1]], g[[2]], g[[3]], test = "Chisq")
  x <- anova(f2, f0, middle = f1)
  expect_equal(rownames(x), c("f0", "middle", "f2"))
  expect_equal(x$Chisq, ref$Deviance, tolerance = 1e-6)
  expect_equal(x[["Pr(>Chisq)"]], ref[["Pr(>Chi)"]], tolerance = 1e-6)
  expect_equal(x$AIC, vapply(g, AIC, 1), tolerance = 1e-6)
  expect_equal(x$BIC, vapply(g, BIC, 1), tolerance = 1e-6)

  # 眾數：只有 AIC 與 BIC
  p1 <- cond_ecm(cond_model(m1, d[c("y", "x")]))
  y <- anova(f0, p1)
  expect_true(all(is.na(y$Chisq)) && all(is.na(y[["Pr(>Chisq)"]])))
  expect_equal(y$BIC, c(BIC(f0), BIC(p1)))
  expect_output(print(y), "p1 has prior = \"map\"")

  # 不同的資料
  other <- d
  other$y[3] <- 1 - other$y[3]
  expect_error(anova(f0, cond_ecm(cond_model(m1, other[c("y", "x")]), prior = "ml")), "different data: `y` differs")
  half <- list(y = d$y[1:40])
  f_half <- cond_ecm(cond_model(m0, half), prior = "ml")
  expect_error(anova(f0, f_half), "`f0` and `f_half` are fits of different data: `y` differs \\(80 and 40 values\\)")
  expect_error(anova(f0), "two or more fits")
  expect_error(anova(f0, g[[1]]), "not a cond_ecm\\(\\) fit")
  # 大模型的概似比較低
  f1$objective <- f1$objective - 50
  expect_warning(w <- anova(f0, f1), "`f1` has more parameters than `f0` and a lower log-likelihood")
  expect_true(all(is.na(w$Chisq)))
})
