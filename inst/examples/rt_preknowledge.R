# Item preknowledge from scores and times (Sinharay, 2020, Table 2), on the licensure data of the LNIRT
# package, items 1 to 170. Test takers with a time of 0 are left out, which leaves the 1,624 test
# takers and the 41 flagged ones of the paper. The 64 compromised items are those of the public
# version of the data; the paper used 63.
#   Lambda_s: speed on the compromised items against speed on the others
#   L_s:      signed likelihood ratio of two abilities against one
#   chi_pf:   person fit of all log times
library(jaba.ir)
library(jaba)

if (!requireNamespace("LNIRT", quietly = TRUE)) stop("this example uses the data of the LNIRT package")
data("CredentialForm1", package = "LNIRT")
time <- as.matrix(CredentialForm1[paste0("idur.", 1:170)])
complete <- rowSums(time == 0) == 0
form <- CredentialForm1[complete, ]
Y <- as.matrix(form[paste0("iraw.", 1:170)])
L <- log(time[complete, ])
d <- cond_data(Y, log_time = L)
compromised <- c(
  1, 3, 4, 7, 8, 9, 10, 14, 15, 21, 22, 25, 26, 29, 30, 35, 38, 40, 41, 43, 50, 53, 54, 58, 59, 61, 62, 67, 68, 72,
  74, 75, 81, 84, 87, 89, 96, 97, 98, 106, 110, 116, 121, 127, 128, 129, 134, 135, 136, 140, 144, 145, 151, 152,
  154, 159, 160, 161, 162, 163, 164, 165, 169, 170
)
flagged <- form$Flagged == 1
cat(sprintf("%d test takers, %d flagged, %d compromised items\n", d$N, sum(flagged), length(compromised)))

# item parameters: posterior means of the joint model. The paper used maximum likelihood; with this many
# test takers the priors hardly matter. cond_ecm() is slow for this many items.
set.seed(1)
fit <- cond_gibbs(cond_model(rt_model("null"), d), n_iter = getOption("rt.n_iter", 1500), n_burn = getOption("rt.n_burn", 500),
  monitor = c("a", "b", "lambda", "sigma2"))
mean_of <- function(name) unname(colMeans(fit$draws[, startsWith(colnames(fit$draws), paste0(name, "["))]))
item <- list(a = mean_of("a"), b = mean_of("b"), lambda = mean_of("lambda"), sigma2 = mean_of("sigma2"))
bad <- seq_len(d$J) %in% compromised

# times: speed is a weighted mean of lambda - log t
w <- 1 / item$sigma2
gap <- rep(item$lambda, each = d$N) - L
speed <- function(s) drop(gap[, s] %*% w[s]) / sum(w[s])
Lambda_s <- (speed(bad) - speed(!bad)) / sqrt(1 / sum(w[bad]) + 1 / sum(w[!bad]))
chi_pf <- drop((gap - speed(rep(TRUE, d$J)))^2 %*% w)

# scores: the ability that fits the responses to the items s best
best <- function(y, s) {
  f <- function(theta) sum(plogis((2 * y[s] - 1) * item$a[s] * (theta - item$b[s]), log.p = TRUE))
  unlist(optimize(f, c(-8, 8), maximum = TRUE))
}
L_s <- apply(Y, 1, function(y) {
  one <- best(y, rep(TRUE, d$J))
  on <- best(y, bad)
  off <- best(y, !bad)
  sign(on[[1]] - off[[1]]) * sqrt(max(0, 2 * (on[[2]] + off[[2]] - one[[2]])))
})

p <- cbind(chi_pf = pchisq(chi_pf, d$J - 1, lower.tail = FALSE), Lambda_s = pnorm(Lambda_s, lower.tail = FALSE), L_s = pnorm(L_s, lower.tail = FALSE))
share <- function(who, level) round(100 * colMeans(p[who, ] < level))
significant <- cbind(others_0.1 = share(!flagged, .001), others_1 = share(!flagged, .01), flagged_0.1 = share(flagged, .001), flagged_1 = share(flagged, .01))
cat("Percent significant at the 0.1% and 1% levels\n")
print(data.frame(significant, Sinharay = c("10 15 27 29", "1 3 22 29", "0 3 10 19")))
cat(sprintf("correlation of L_s and Lambda_s among the flagged: %.2f (Sinharay: .48)\n", cor(L_s[flagged], Lambda_s[flagged])))
