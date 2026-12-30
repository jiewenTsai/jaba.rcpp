# Your own M step: the closed form for the loadings of a one-factor model
#
#   x[i] = l[item] * theta[person] + error,   error ~ N(0, s^2),   l ~ N(0, 1),   theta ~ N(0, 1)
#
# Given the posterior of theta, the expected log density of l[j] is a parabola. Its top is
#   l[j] = sum_i x[i] E(theta) / s^2  /  (sum_i E(theta^2) / s^2 + 1),   over the rows i of item j.
library(jaba.graph)
library(jaba.rcpp)

set.seed(1)
N <- 300
J <- 6
d <- list(N = N, J = J, person = rep(1:N, J), item = rep(1:J, each = N))
d$x <- rep(seq(0.5, 1.5, length.out = J), each = N) * rnorm(N)[d$person] + rnorm(N * J, 0, 0.7)

m <- jaba_model({
  l     ~ normal(0, 1, dim = J)
  s     ~ half_normal(1)
  theta ~ normal(0, 1, dim = N)
  x     ~ normal(l[item] * theta[person], s) |> manifest()
})

loadings <- function(x, target, values, posterior) {
  t1 <- rowSums(posterior$weights * posterior$nodes[, , 1])
  t2 <- rowSums(posterior$weights * posterior$nodes[, , 1]^2)
  num <- tapply(d$x * t1[d$person], d$item, sum) / values$s^2
  den <- tapply(t2[d$person], d$item, sum) / values$s^2 + 1
  num / den
}

g <- jaba_graph(m, d) |> integrate_out(theta)
own <- fit(g, ecm(m_step = list(l = loadings)))
ref <- fit(g, ecm())
print(max(abs(coef(own) - coef(ref))))
print(c(own = own$n_steps, built_in = ref$n_steps))
