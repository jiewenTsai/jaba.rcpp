# birtRcpp 0.3.0 的數值（fixtures/birt_*.rds，由 data-raw/birt_fixtures.R 產生）與對應的 jaba 模型。
#
#   birt_ref("ecm")                 讀一個檔案：data、ecm、quantile、tests、gibbs、vi
#   birt_data("null")               模擬資料，長格式，直接給 cond_model()
#   birt_model("null", ...)         birtRcpp 的內建模型寫成 jaba 模型，先驗是 rtirt_priors() 的預設值
#   birt_long(500, 100)             很多題的資料，重做 birt_ref("ecm")$long 用的那一份
#
# 模型：irt（能力對 x 迴歸）、null（能力與速度相關）、latreg（兩者都對 x 迴歸）、latent（速度對能力與 x）、
# cross（時間對能力，題目各有 rho）。
# 速度的變異數可以固定的是 null、latreg、cross。參數：a、b、lam、s2、b1、b2、cc、v、rho（說明在 data-raw 的檔案）。
# birt_ref("ecm") 的名稱是「模型_2pl 或 1pl_free、fixed 或 map」，quantile 是「模型_型式_速度變異數_分位數」。

birt_ref <- function(name) readRDS(test_path("fixtures", paste0("birt_", name, ".rds")))

birt_long_format <- function(Y, lt = NULL, x = NULL) {
  N <- nrow(Y)
  J <- ncol(Y)
  d <- list(N = N, J = J, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), y = as.vector(Y))
  if (!is.null(lt)) d$lt <- as.vector(lt)
  if (!is.null(x)) d$x <- x
  d
}

birt_data <- function(w) {
  s <- birt_ref("data")[[w]]
  birt_long_format(s$Y, s$lt, s$x)
}

# birtRcpp 的 sim_para() 與 sim_data()（model = "null"）照同樣的亂數順序重寫
birt_long <- function(N = 500, J = 100, seed = 11) {
  set.seed(seed)
  z <- matrix(stats::rnorm(2 * N), N)
  a <- abs(stats::rnorm(J, 1, 0.2))
  b <- stats::rnorm(J, 0, 0.5)
  s2 <- stats::rlnorm(J, log(0.3), 0.2)
  lam <- stats::rnorm(J, 4, 0.2)
  cv <- 0.3 * sqrt(0.3)
  person <- z %*% chol(matrix(c(1, cv, cv, 0.3), 2))
  p <- stats::plogis(outer(person[, 1], a) - matrix(a * b, N, J, byrow = TRUE))
  Y <- matrix(stats::rbinom(N * J, 1, p), N)
  lt <- matrix(lam, N, J, byrow = TRUE) - person[, 2] + matrix(stats::rnorm(N * J), N) * matrix(sqrt(s2), N, J, byrow = TRUE)
  birt_long_format(Y, lt)
}

# type = "1pl" 沒有 a。speed = "fixed"：速度的變異數是 1（null、latreg 的 cc 就是相關）。
# quantile：cross 的 log 時間、latent 的速度換成 ALD，s2 或 v 是它的尺度
# flat = TRUE：迴歸係數與速度變異數的先驗是平的（birtRcpp 的 ecm(prior = "map") 只有題目參數有先驗）
birt_model <- function(w, type = "2pl", speed = "free", quantile = NULL, flat = FALSE) {
  fixed <- speed == "fixed"
  uses <- \(...) w %in% c(...)
  coef_prior <- \(v) bquote(.(as.name(v)) ~ normal(0, .(if (flat) 1000 else 1)))
  terms <- list(
    if (type == "2pl") quote(a ~ normal(1, 1, dim = J, lower = 0)),
    quote(b ~ normal(0, 3, dim = J)),
    if (!uses("irt")) quote(lam ~ normal(0, 10, dim = J)),
    if (!uses("irt")) quote(s2 ~ half_t_var(3, 1, dim = J)),
    if (uses("irt", "latreg")) coef_prior("b1"),
    if (uses("latreg", "latent")) coef_prior("b2"),
    if (uses("null", "latreg", "latent")) if (fixed) quote(cc ~ uniform(-1, 1)) else coef_prior("cc"),
    if (uses("cross")) quote(rho ~ normal(0, 1, dim = J)),
    if (!uses("irt") && !fixed) if (flat) quote(v ~ uniform(0, 1000)) else quote(v ~ half_t_var(3, 1)),
    if (uses("irt", "latreg")) quote(theta ~ normal(b1 * x, 1, dim = N) |> quadrature()) else
      quote(theta ~ normal(0, 1, dim = N) |> quadrature())
  )
  if (!uses("irt")) {
    mean <- switch(w, null = quote(cc * theta), latreg = quote(b2 * x + cc * (theta - b1 * x)), latent = quote(b2 * x + cc * theta),
      cross = 0)
    sd <- if (!fixed) quote(sqrt(v)) else if (uses("cross")) 1 else quote(sqrt(1 - cc^2))
    speed_prior <- if (uses("latent") && !is.null(quantile)) bquote(asymmetric_laplace(.(mean), v, .(quantile), dim = N)) else
      bquote(normal(.(mean), .(sd), dim = N))
    terms <- c(terms, bquote(zeta ~ quadrature(.(speed_prior))))
  }
  terms <- c(terms, if (type == "2pl") quote(y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)) else
    quote(y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)))
  if (!uses("irt")) {
    mean <- if (uses("cross")) quote(lam[item] - zeta[person] - rho[item] * theta[person]) else quote(lam[item] - zeta[person])
    terms <- c(terms, if (uses("cross") && !is.null(quantile)) bquote(lt ~ asymmetric_laplace(.(mean), s2[item], .(quantile), observed = TRUE)) else
      bquote(lt ~ normal(.(mean), sqrt(s2[item]), observed = TRUE)))
  }
  body <- as.call(c(as.name("{"), Filter(Negate(is.null), terms)))
  eval(bquote(jaba.graph::jaba_model(.(body))))
}

# birt_ref("ecm") 的一筆換成 cond_ecm(init = ) 可以用的起始值，或拿來比較
birt_values <- function(ref, cm) ref$values[intersect(names(ref$values), cm$est_vars)]
