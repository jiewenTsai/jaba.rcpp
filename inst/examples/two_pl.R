# 2PL: the same jaba_model() with gibbs() and with ecm()
library(jaba.graph)
library(jaba.rcpp)

set.seed(1)
n_person <- 300
n_item <- 6
theta_true <- rnorm(n_person)
a_true <- runif(n_item, 0.7, 1.6)
b_true <- rnorm(n_item)
person <- rep(seq_len(n_person), times = n_item)
item <- rep(seq_len(n_item), each = n_person)
eta <- a_true[item] * (theta_true[person] - b_true[item])
y <- rbinom(n_person * n_item, 1, plogis(eta))
data <- list(y = y, person = person, item = item, N = n_person, J = n_item)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
g <- jaba_graph(model, data)

fit_gibbs <- fit(g, gibbs(draws = 2000, warmup = 1000))
print(fit_gibbs$plan)                                     # how every variable is updated
print(summary(fit_gibbs, pars = c("a", "b"), diagnostics = "rank"))

fit_ml <- fit(g |> integrate_out(theta), ecm("ml"))
print(fit_ml)

comparison <- data.frame(
  true = c(a_true, b_true),
  gibbs = colMeans(as.matrix(fit_gibbs))[names(coef(fit_ml))],
  ml = coef(fit_ml)
)
print(round(comparison, 2))
