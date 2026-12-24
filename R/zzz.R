# 套件載入時登記的分配：SD 的 half-t 先驗，以及同一個先驗寫在變異數上的樣子。
# half_t_var(df, scale) 是 v = s^2、s ~ half_t(df, scale) 的密度：
#   p(v) = 2 dt(sqrt(v) / A, df) / A * 1 / (2 sqrt(v))

half_t_logd <- function(x, df, scale) {
  ifelse(x >= 0, log(2) + stats::dt(x / scale, df, log = TRUE) - log(scale), -Inf)
}

half_t_var_logd <- function(x, df, scale) {
  ifelse(x > 0, stats::dt(sqrt(pmax(x, 0)) / scale, df, log = TRUE) - log(scale) - log(pmax(x, 0)) / 2, -Inf)
}

register_half_t <- function() {
  cond_distribution("half_t", c("df", "scale"), logd = half_t_logd, support = c(0, Inf),
    rand = function(n, df, scale) scale * abs(stats::rt(n, df)), center = function(df, scale) scale)
  cond_distribution("half_t_var", c("df", "scale"), logd = half_t_var_logd, support = c(0, Inf),
    rand = function(n, df, scale) (scale * stats::rt(n, df))^2, center = function(df, scale) scale^2)
}

.onLoad <- function(libname, pkgname) {
  register_half_t()
}
