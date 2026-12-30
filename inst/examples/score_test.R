# Do the item parameters depend on a variable of the persons (DIF, measurement invariance)?
# One fit is enough: the scores of the persons at the maximum of the likelihood go to strucchange::sctest()
# (Merkle & Zeileis, 2013; Zeileis & Hornik, 2007).
library(jaba.graph)
library(jaba.rcpp)
library(strucchange)

# 500 persons, 6 items; item 2 is harder for older persons
set.seed(1)
N <- 500
J <- 6
age <- runif(N, 20, 60)
theta <- rnorm(N)
b <- seq(-1, 1, length.out = J)
d <- c(list(N = N, J = J), expand.grid(person = 1:N, item = 1:J))
d$y <- with(d, rbinom(N * J, 1, plogis(theta[person] - b[item] - 0.04 * (item == 2) * (age[person] - 40))))

rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
f <- fit(jaba_graph(rasch, d) |> integrate_out(theta), ecm("ml"))

# all items together. sandwich = FALSE uses the cross-product of the scores
print(sctest(f, order.by = age, functional = "DM", sandwich = FALSE))

# item by item
p <- sapply(names(coef(f)), \(v) sctest(f, order.by = age, functional = "DM", sandwich = FALSE, parm = v)$p.value)
print(round(p.adjust(p, "holm"), 4))

# a moderator with ties: use ordered() and "WDMo", so that the order of persons with the same value does not matter
decade <- ordered(10 * age %/% 10)
print(sctest(f, order.by = decade, functional = "WDMo", sandwich = FALSE))

# groups without an order
print(sctest(f, order.by = factor(sample(c("a", "b", "c"), N, TRUE)), functional = "LMuo", sandwich = FALSE))
