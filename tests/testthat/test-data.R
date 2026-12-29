# cond_data()：寬格式與長格式、缺失的格子、每一句訊息

make_wide <- function(n = 60, J = 4, seed = 16) {
  set.seed(seed)
  q <- paste0("q", seq_len(J))
  Y <- matrix(rbinom(n * J, 1, 0.5), n, dimnames = list(NULL, q))
  T <- matrix(rlnorm(n * J, 3), n, dimnames = list(NULL, paste0(q, "_sec")))
  data.frame(pid = sprintf("P%02d", seq_len(n)), Y, T, age = as.numeric(scale(rnorm(n))))
}
q <- paste0("q", 1:4)
sec <- paste0(q, "_sec")
to_long <- function(w) data.frame(pid = rep(w$pid, 4), task = rep(q, each = nrow(w)), correct = unlist(w[q], use.names = FALSE),
  rt = unlist(w[sec], use.names = FALSE), age = rep(w$age, 4))

test_that("wide data: names, order, labels", {
  w <- make_wide()
  d <- cond_data(q, time = sec, cov = "age", id = "pid", data = w)
  expect_s3_class(d, "jaba_cond_data")
  expect_true(is.list(d))
  expect_equal(c(d$N, d$J), c(60, 4))
  expect_equal(d$y, as.integer(as.matrix(w[q])))
  expect_equal(d$lt, as.numeric(log(as.matrix(w[sec]))))
  expect_equal(as.integer(d$person), rep(1:60, 4))
  expect_equal(levels(d$item), q)
  expect_equal(d$age, w$age)
  expect_equal(d$X, cbind(age = w$age))
  expect_equal(attr(d, "id"), w$pid)
  expect_equal(attr(d, "items"), q)
  expect_equal(attr(d, "coords")$item, q)
  expect_output(print(d), "60 persons x 4 items, 240 responses, 240 response times")
  # 矩陣與 log 時間；沒有名稱的題目
  M <- unname(as.matrix(w[q]))
  d2 <- cond_data(M, log_time = log(as.matrix(w[sec])))
  expect_equal(levels(d2$item), sprintf("item%02d", 1:4))
  expect_equal(d2$lt, d$lt)
  expect_identical(d2$person, rep(1:60, 4))
  expect_equal(cond_data(M == 1)$y, d$y)
})

test_that("long data give the same list, in any order of the rows", {
  w <- make_wide()
  w[[q[2]]][3] <- NA
  w[[sec[1]]][c(5, 9)] <- NA
  expect_message(a <- cond_data(q, time = sec, cov = "age", id = "pid", data = w), "left out 1 missing responses and 2 missing times")
  long <- to_long(w)
  expect_message(b <- cond_data("correct", time = "rt", cov = "age", person = "pid", item = "task", data = long), "left out")
  expect_equal(a, b)
  expect_equal(c(length(a$y), length(a$lt)), c(239, 238))
  # 打亂的列；題目是 factor 時照水準排
  set.seed(1)
  long$task <- factor(long$task, q)
  long$pid <- factor(long$pid, w$pid)
  mixed <- long[sample(nrow(long)), ]
  expect_equal(suppressMessages(cond_data("correct", time = "rt", cov = "age", person = "pid", item = "task", data = mixed)), a)
  # 少了的列就是缺失
  expect_equal(suppressMessages(cond_data("correct", person = "pid", item = "task", data = long[!is.na(long$correct), ])),
    suppressMessages(cond_data(q, id = "pid", data = w)))
})

test_that("missing cells: the fit equals the fit of the reduced long data", {
  s <- birt_ref("data")$null
  Y <- s$Y
  L <- s$lt
  set.seed(2)
  Y[sample(length(Y), 40)] <- NA
  L[sample(length(L), 50)] <- NA
  Y[7, ] <- NA
  L[7, ] <- NA
  expect_message(d <- cond_data(Y, log_time = L), "1 persons without any data")
  expect_equal(d$N, 199)
  expect_equal(attr(d, "id"), setdiff(1:200, 7))
  fit <- cond_ecm(cond_model(rt_model("null"), d))
  # 手工整理的長格式：person 重新編號
  p <- rep(seq_len(200), 6)
  i <- rep(1:6, each = 200)
  new <- cumsum(seq_len(200) != 7)
  hand <- list(N = 199, J = 6, y = Y[!is.na(Y)], person = new[p[!is.na(Y)]], item = i[!is.na(Y)], lt = L[!is.na(L)],
    person_t = new[p[!is.na(L)]], item_t = i[!is.na(L)])
  want <- cond_ecm(cond_model(rt_model("null"), hand))
  for (v in names(want$values)[1:6]) expect_equal(as.numeric(fit$values[[v]]), as.numeric(want$values[[v]]), tolerance = 1e-8)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(want)), tolerance = 1e-10)
  expect_equal(names(coef(fit))[1], "a[item01]")
})

test_that("coords come with the data: dim = \"item\" works", {
  d <- cond_data(q, id = "pid", data = make_wide())
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = "item")
    theta ~ normal(0, 1, dim = "person") |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  expect_equal(names(coef(cond_ecm(cond_model(m, d)))), sprintf("b[%s]", q))
})

test_that("responses: coding, text, no variation", {
  w <- make_wide()
  expect_error(cond_data(as.matrix(w[q]) + 1), "coded 1/2; recode it to 0/1, for example resp - 1$")
  expect_error(cond_data(as.matrix(w[q]) * 2 - 1), "for example (resp - -1) / 2", fixed = TRUE)
  expect_error(cond_data(matrix(0:3, 8, 3)), "must be 0/1.*0, 1, 2, 3.*ordered_logistic")
  text <- w
  text[q] <- lapply(text[q], \(x) ifelse(x == 1, "correct", "wrong"))
  expect_error(cond_data(q, data = text), "function(x) as.integer(x == \"correct\"))", fixed = TRUE)
  f <- w
  f[q] <- lapply(f[q], factor)
  expect_error(cond_data(q, data = f), "as.integer(x == \"1\")", fixed = TRUE)
  long <- to_long(text)
  expect_error(cond_data(long$correct, person = long$pid, item = long$task), "values: \"")
  one <- w
  one$q2 <- 1
  expect_error(cond_data(q, data = one), "items without variation.*q2 = 1")
  one$q2 <- NA_real_
  expect_error(cond_data(q, data = one), "q2 = no response")
  expect_error(cond_data(c("q1", "zz"), data = w), "zz")
  expect_error(cond_data(c("q1", "q22"), data = w), "Did you mean `q2`")
  expect_error(cond_data("q1"), "pass the data frame")
  expect_error(cond_data(q, data = as.matrix(w)), "must be a data frame")
})

test_that("times: units, logs, zero, flat, size", {
  w <- make_wide()
  Y <- w[q]
  T <- w[sec]
  expect_no_warning(cond_data(Y, T))
  expect_warning(ms <- cond_data(Y, T * 1000), "divide them by 1000")
  expect_equal(ms$lt, cond_data(Y, T)$lt + log(1000))
  expect_warning(cond_data(Y, log(T + 1)), "already log times")
  expect_warning(cond_data(Y, log_time = T), "raw seconds")
  T0 <- T
  T0[2, 2] <- 0
  expect_error(cond_data(Y, T0), "positive seconds.*NA first")
  T0[2, 2] <- -1
  expect_error(cond_data(Y, T0), "log_time")
  expect_error(cond_data(Y, T, log(T)), "either `time`")
  expect_error(cond_data(Y, T[, 1:3]), "60 x 3 but `resp` is 60 x 4")
  flat <- T
  flat[[2]] <- 20
  expect_warning(cond_data(Y, flat), "without variation.*q2")
  expect_error(cond_data(Y, lapply(T, as.character) |> as.data.frame()), "`time`: non-numeric")
})

test_that("covariates: centred, numeric, complete, one per person, names", {
  w <- make_wide()
  expect_warning(cond_data(w[q], cov = w$age + 5), "not centred \\(x1 mean 5")
  w$gender <- rep(c("F", "M"), 30)
  w$grade <- factor(rep(1:3, 20))
  expect_error(cond_data(q, cov = "gender", data = w), "`cov`: non-numeric columns: gender. Covariates must be numeric", fixed = TRUE)
  expect_error(cond_data(q, cov = "grade", data = w), "model.matrix(~ grade, data)[, -1]", fixed = TRUE)
  dummies <- scale(model.matrix(~grade, w)[, -1], scale = FALSE)
  expect_equal(ncol(cond_data(q, cov = dummies, data = w)$X), 2)
  expect_error(cond_data(q, cov = dummies[1:5, ], data = w), "5 rows; `resp` has 60 persons")
  h <- w
  h$age[4] <- NA
  expect_error(cond_data(q, cov = "age", data = h), "1 missing values in 1 persons")
  names(w)[names(w) == "age"] <- "N"
  expect_error(cond_data(q, cov = "N", data = w), "`N` has the name of another part")
  names(w)[names(w) == "N"] <- "my age"
  expect_error(cond_data(q, cov = "my age", data = w), "rename it, for example `my.age`")
  long <- to_long(make_wide())
  long$age[1] <- 9
  expect_error(cond_data("correct", cov = "age", person = "pid", item = "task", data = long), "age changes within a person")
})

test_that("shape: long data without person and item, repeated ids and cells", {
  w <- make_wide()
  long <- to_long(w)
  expect_error(cond_data("correct", time = "rt", id = "pid", data = long), "long format (1 item, 60 distinct ids on 240 rows)", fixed = TRUE)
  expect_error(cond_data("correct", time = "rt", id = "pid", data = long),
    "cond_data(resp = \"correct\", time = \"rt\", person = \"pid\", item = \"task\", data = ...)", fixed = TRUE)
  expect_error(cond_data("correct", data = long), "long format (1 item", fixed = TRUE)
  expect_error(cond_data(q, id = "pid", data = rbind(w, w)), "60 distinct ids on 120 rows")
  twice <- w
  twice$pid[2] <- twice$pid[1]
  expect_warning(d <- cond_data(q, id = "pid", data = twice), "1 repeated value (P01)", fixed = TRUE)
  expect_equal(d$person[1:3], 1:3)
  expect_error(cond_data("correct", person = "pid", data = long), "both `person` and `item`")
  expect_error(cond_data("correct", person = "pid", item = "tsk", data = long), "Did you mean `task`")
  expect_error(cond_data("correct", person = "pid", item = "task", data = rbind(long, long[1, ])), "1 rows repeat a person and an item \\(first: person P01, item q1, row 241")
  expect_error(cond_data(q, id = "nope", data = w), "`id` column `nope`")
})
