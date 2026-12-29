# 經驗信度：EAP 的變異數佔 EAP 變異數加平均事後變異數的比例

#' Reliability of the person estimates
#'
#' The empirical reliability of the posterior means (EAP) of each latent
#' variable: `var(EAP) / (var(EAP) + mean(SD^2))`, where `SD` is the posterior
#' standard deviation of a person.
#'
#' In a model where the mean of the latent variable depends on covariates or
#' groups, the differences between the predicted means count as true variance.
#'
#' @param fit A fit from [cond_ecm()] or draws from [cond_gibbs()].
#' @param vars Latent variables, by name; see [cond_scores()].
#' @return A named vector, one value per latent variable.
#' @examples
#' set.seed(1)
#' d <- list(person = rep(1:200, 5), item = rep(1:5, each = 200), N = 200, J = 5)
#' d$y <- rbinom(1000, 1, plogis(rnorm(200)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.graph::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cond_reliability(cond_ecm(cond_model(m, d)))
#' @export
cond_reliability <- function(fit, vars = NULL) {
  s <- person_moments(fit, vars, "cond_reliability()")
  between <- apply(s$mean, 2, stats::var)
  stats::setNames(between / (between + colMeans(s$sd^2)), colnames(s$mean))
}
