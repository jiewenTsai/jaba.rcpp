# 平滑曲線：能力隨年齡改變。同一份 jaba_model() 跑 ECM 與 Gibbs，比較兩條曲線
library(jaba.graph)
library(jaba.rcpp)

set.seed(1)
n_person <- 500
n_item <- 10
age <- round(runif(n_person, 6, 18), 1)
true_curve <- function(age) 0.8 * sin((age - 6) / 12 * 1.5 * pi)
theta_true <- true_curve(age) + rnorm(n_person)
a_true <- runif(n_item, 0.8, 1.8)
d_true <- rnorm(n_item)
person <- rep(seq_len(n_person), times = n_item)
item <- rep(seq_len(n_item), each = n_person)
y <- rbinom(n_person * n_item, 1, plogis(a_true[item] * theta_true[person] + d_true[item]))

# 每個人一個年齡（不是每個作答一個）
sm <- smooth_basis(age)
print(sm)

model <- jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 2, dim = J)
  slope    ~ normal(0, 1)
  curve_sd ~ gamma(2, 2)                                 # 曲線離直線的典型距離
  w        ~ normal(0, curve_sd, dim = K)                # 彎曲的部分
  curve   <- slope * line + wiggle %*% w
  theta    ~ normal(curve, 1, dim = N)
  y        ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})

g <- jaba_graph(model, list(y = y, person = person, item = item, N = n_person, J = n_item,
  line = sm$line, wiggle = sm$wiggle, K = sm$K))

# ECM 把 w 和 theta 積分掉
fit_ecm <- fit(g |> integrate_out(w, theta), ecm(integral = list(w = laplace(), theta = quadrature())))
print(fit_ecm)
print(round(coef(fit_ecm)[c("slope", "curve_sd")], 3))

fit_gibbs <- fit(g, gibbs(draws = 2000, warmup = 1000, chains = 1, control = list(monitor = c("slope", "curve_sd", "w"))))

# 曲線的平均是 0：題目參數 d 決定水準
ages <- seq(6, 18, by = 2)
ecm <- smooth_curve(fit_ecm, sm, at = ages)
gibbs <- smooth_curve(fit_gibbs, sm, at = ages)
print(round(data.frame(age = ages, true = true_curve(ages) - mean(true_curve(age)),
  ecm = ecm$curve, ecm_se = ecm$se, gibbs = gibbs$curve, gibbs_se = gibbs$se), 2))

cv <- smooth_curve(fit_ecm, sm)
matplot(cv$x, cv[c("curve", "lower", "upper")], type = "l", lty = c(1, 2, 2), col = 1, xlab = "age", ylab = "ability")
lines(cv$x, true_curve(cv$x) - mean(true_curve(age)), col = "grey60", lwd = 2)
