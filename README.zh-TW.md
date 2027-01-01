# jaba

[English](README.md) | 繁體中文

jaba 讀 `jaba_model()` 寫的模型，替每個參數區塊決定怎麼更新，再用同一份計畫跑 Gibbs 抽樣或 ECM。兩個都是 jaba.graph 的 `fit()` 的方法：`fit(g, ecm())` 與 `fit(g, gibbs())`。你只要寫模型，不用手推全條件分配。

版本：0.12.0。各版本的變動見 [NEWS.md](NEWS.md)。

這個套件還在開發中。介面可能再改，還沒有送 CRAN，也還沒有對應的論文。和其他軟體的對照見[已經驗證的結果](#已經驗證的結果)，限制見[目前的限制](#目前的限制)。

## 用詞

有些詞在這裡有固定的意思。

| 這裡的詞 | 意思 |
|---|---|
| 宣告 | 模型的一行：先驗（`b ~ normal(0, 1.5, dim = J)`）或概似（`y ~ bernoulli(...)`） |
| 區塊 | 同一個變數的所有參數，一起更新，例如全部的斜率 `a` |
| 子宣告 | 讀到這個區塊的宣告，也就是它全條件分配裡的一個因子 |
| 計畫、更新方式 | 每個區塊的全條件分配用哪一種形式：共軛抽樣（常態、Gamma 等）或 Metropolis–Hastings（MH） |
| 擴充變數 | 資料擴充的輔助變數。logit 用 Pólya–Gamma，probit 用 Albert 與 Chib 的潛在常態反應 |
| 掃描 | Gibbs 的一輪，每個區塊各更新一次 |
| 積分變數 | 用 `integrate_out()` 消去的潛在變數或隨機效果：IRT 的能力、CFA 的因素、混合模型的隨機效果、潛在類別 |
| 節點 | 求積點 |
| 單位 | 帶著潛在變數的層級：人、受試者、群 |
| `ecm("ml")` | 邊際最大概似，和 mirt、lavaan、lme4 相同 |
| `ecm("map")` | 事後眾數，目標函數包含參數的先驗 |
| ECM、CM 步 | M 步拆成一個區塊一步的 EM |

## 安裝

需要 R 4.4 以上和 C++ 編譯器（Windows 用 Rtools）。

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.graph")
remotes::install_github("jiewenTsai/jaba.rcpp")
```

C++ 的抽樣器與分配核心已經放在 `src/libjaba/`，不用另外裝。

## 相關套件

| 套件 | 做什麼 |
|---|---|
| [jaba.graph](https://github.com/jiewenTsai/jaba.graph) | 模型語言 `jaba_model()`、`jaba_graph()`、`fit()`，以及擬合之後的通用函數 |
| jaba.rcpp | 這個套件。`ecm()` 與 `gibbs()`，從圖規劃條件更新，核心是 C++ |
| [jaba.torch](https://github.com/jiewenTsai/jaba.torch) | 變分推論 `cvb()`、`iwvi()`，用 Python 套件 pyjaba 計算 |
| [jaba.nuts](https://github.com/jiewenTsai/jaba.nuts) | NUTS 抽樣，當對照答案 |
| [jw.tutor](https://github.com/jiewenTsai/jw.tutor) | 中文與英文的教學 |

## 開始使用

這份文件的程式可以從頭到尾在同一個 R 裡跑完。`fit()` 印的提示在這裡省略。資料是模擬的 2PL（200 人、8 題），長格式，一列一個作答。

```r
library(jaba.graph)
library(jaba.rcpp)

set.seed(1)
N <- 200
J <- 8
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
theta <- rnorm(N)
a <- runif(J, 0.7, 1.5)
b <- rnorm(J)
y <- rbinom(N * J, 1, plogis(a[item] * (theta[person] - b[item])))
data <- list(y = y, person = person, item = item, N = N, J = J)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
g <- jaba_graph(model, data)

f <- fit(g |> integrate_out(theta), ecm())      # 事後眾數，能力積分掉
f
#> jaba ECM (map): 16 iterations, converged = TRUE, objective = -904.468572
#> Nodes: theta 15; placed for every person, 2 times
#> SQUAREM: 30 ECM steps, 14 of 14 extrapolations accepted
#> E-step on 80 response patterns of 200 persons
print(summary(f), digits = 3)                   # 估計值、標準誤、區間
#> Posterior mode, 95% intervals
#> par   estimate     se       z       p   lower   upper
#> a[1]     1.340  0.313                   0.847   2.119
#> a[2]     0.780  0.196                   0.477   1.276
#> a[3]     1.422  0.277                   0.971   2.085
#> a[4]     1.597  0.297                   1.109   2.300
#> a[5]     1.010  0.231                   0.645   1.580
#> a[6]     0.998  0.232                   0.633   1.573
#> a[7]     0.872  0.218                   0.535   1.423
#> a[8]     1.259  0.258                   0.843   1.880
#> b[1]    -1.989  0.337  -5.899  <0.001  -2.650  -1.328
#> b[2]     2.735  0.590   4.634  <0.001   1.578   3.891
#> b[3]     0.568  0.154   3.687  <0.001   0.266   0.871
#> b[4]     0.304  0.133   2.278   0.023   0.042   0.565
#> b[5]     0.183  0.172   1.063   0.288  -0.154   0.520
#> b[6]     0.479  0.190   2.525   0.012   0.107   0.850
#> b[7]    -0.140  0.189  -0.742   0.458  -0.511   0.230
#> b[8]     0.543  0.165   3.286   0.001   0.219   0.866
#> The standard errors, z and p include the priors.
logLik(f)
#> 'log Lik.' -887.9257 (df=16)
head(predict(f, type = "theta"), 3)             # 個人分數：事後平均與標準差
#>                 mean        sd
#> theta[1] -0.18159920 0.5801474
#> theta[2] -0.07756042 0.5752862
#> theta[3] -1.02886874 0.6413157
reliability(f)
#>     theta
#> 0.6449868

set.seed(1)
s <- fit(g, gibbs(draws = 1000, warmup = 500))  # 四條鏈
print(summary(s, pars = "a", diagnostics = "rank"), digits = 3)
#> par    mean     sd   q2.5    q50  q97.5  ess_bulk  ess_tail   rhat
#> a[1]  1.327  0.313  0.756  1.311  1.972  1367.321  1751.949  1.003
#> a[2]  0.793  0.194  0.468  0.776  1.220  1839.754  1965.805  1.002
#> a[3]  1.423  0.292  0.904  1.406  2.042   985.628  1581.138  1.004
#> a[4]  1.593  0.297  1.036  1.577  2.190  1128.346  1875.002  1.001
#> a[5]  1.001  0.236  0.564  0.990  1.485  1307.871  2069.571  1.004
#> a[6]  0.990  0.241  0.562  0.977  1.504  1120.514  1882.661  1.001
#> a[7]  0.858  0.229  0.430  0.845  1.351  1129.108  2130.207  1.001
#> a[8]  1.253  0.269  0.756  1.244  1.828  1195.123  1941.622  1.001
```

`ecm("map")`（預設）求事後眾數。這時 `logLik()` 是眾數上的對數概似，不含先驗，`AIC()` 與 `BIC()` 用它計算。`ecm("ml")` 求概似本身的最大值。這份資料的第 2 題和能力幾乎沒有關係，最大概似給它一個極端的難度：

```r
f_ml <- fit(g |> integrate_out(theta), ecm("ml"))
c(map = coef(f)[["b[2]"]], ml = coef(f_ml)[["b[2]"]])
#>      map       ml
#> 2.734537 5.509149
```

`fit(g, gibbs(init = f))` 讓鏈從一次擬合出發。`fit(g |> integrate_out(theta), gibbs())` 抽的是同一個後驗；`loo::loo()` 由此知道 `theta` 屬於人，會把它積分掉。

四條鏈從不同的點出發。R-hat 接近 1 表示它們一致，常用的標準是小於 1.01，而且有效抽樣至少 400。類別換標籤、或全部變號之後事後分配不變時，各鏈會換到同一組標籤（`align = TRUE`）。

## 擬合之後可以做什麼

| 工作 | 函數 |
|---|---|
| 估計值與標準誤 | `summary()`、`coef()`、`confint()`、`vcov(f, method = )`：Louis 資訊、數值 Hessian、外積或 sandwich |
| 每個變數怎麼更新 | `f$plan` |
| 畫估計值或軌跡 | `plot(f)`、`plot(f, "trace")` |
| 一題一列的表 | `as.data.frame(summary(f), wide = TRUE)` |
| 個人分數、類別、預期的作答 | `predict()`（jaba.graph） |
| 信度、個人適配、從擬合產生新資料 | `reliability()`、`person_fit()`、`simulate()`（jaba.graph） |
| `ecm()` 之後比較模型 | `anova()`、`AIC()`、`BIC()`（jaba.graph） |
| `gibbs()` 之後比較模型 | `loo::loo()`、`loo::waic()`、`loo::loo_compare()` |
| 鏈有沒有收斂 | `summary(s, diagnostics = "rank")`，或 `posterior::as_draws(s)` 接 posterior 的函數；`coda::as.mcmc.list(s)` |
| 參數會不會隨人的變數改變（DIF） | `strucchange::sctest()`，用 `ecm("ml")` 的擬合 |
| 穩健與群集標準誤 | `sandwich::sandwich()`、`sandwich::vcovCL()` |
| 寬表或長表換成資料 | `jaba_data()`（jaba.graph） |
| 參數回復與模擬研究 | SimDesign 套件 |

支援的模型：IRT（2PL、probit、PCM、GPCM、GRM、NRM、TPPCM）、多群組、bifactor、潛在類別與混合模型、認知診斷模型、CFA、成長曲線與 SEM、作答時間模型、平滑曲線、貝氏 lasso、尖峰與厚板先驗。`?ecm` 列出所有分配。多群組、bifactor、lasso、尖峰與厚板沒有專節，模型在 `tests/testthat/`（`test-start.R`、`test-bifactor.R`、`test-lasso.R`、`test-spikeslab.R`）。

### 只擬合一次就檢查 DIF

`strucchange::sctest()` 檢定參數會不會沿著人的某個變數改變（Merkle 與 Zeileis，2013）。它需要每個人在最大概似上的分數，由擬合的結果提供。

```r
rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
f_rasch <- fit(jaba_graph(rasch, data) |> integrate_out(theta), ecm("ml"))
set.seed(1)
age <- runif(N, 20, 60)
strucchange::sctest(f_rasch, order.by = age, functional = "DM", sandwich = FALSE)$p.value
#> [1] 0.2910322
```

很多人的值相同時，用 `order.by = ordered(age)` 與 `functional = "WDMo"`。`inst/examples/score_test.R` 有逐題的檢定。

## 作答與作答時間

`inst/examples/rt_models.R` 有五個完整的模型可以照抄：只有作答、作答與對數常態的時間、能力與速度有共變數、速度對能力做迴歸、能力影響每一題的對數時間。註解寫了 Rasch、時間有離群值、分位數模型各要改哪一行。那裡的其他程式擬合文獻上的模型：testlet、多個向度的能力、測驗中會變的速度、條件相依、LNIRT 套件的模型。

中文與英文的教學在套件 [jw.tutor](https://github.com/jiewenTsai/jw.tutor)。

## 規劃器怎麼決定

每個要估的變數是一個區塊。同時符合三個條件，就用精確的常態抽樣（`normal`）：

1. 先驗是常態，可以截斷。
2. 讀到它的宣告都是 logit、probit 或常態概似。
3. 它在線性預測式裡是一次式，而且不出現在尺度參數裡。

第 3 點從式子讀出來：預測式要能寫成 `c0 + c1 * x`。所以 2PL 的 `a`、`b`、`theta` 都是常態區塊，`theta / s` 裡的 `s` 不是。

精確度區塊用精確的 Gamma 抽樣（`gamma`）。條件有三個：先驗是沒有截斷的 `gamma(alpha, beta)`；讀到它的宣告都是常態或對數常態概似，平均不含這個區塊；精確度 `1 / sd^2` 等於 `c * x`，`c` 不含這個區塊。例如 `y ~ normal(mu, 1 / sqrt(tau))`，或階層的 `beta ~ normal(0, 1 / sqrt(phi))`。這也從式子讀出來。條件分配是 Gamma(alpha + n / 2, beta + Σ c r² / 2)，r 是反應減平均。

變異數區塊用精確的逆 Gamma 抽樣（`invgamma`）。條件相同，先驗換成 `inv_gamma(alpha, beta)`（Stan 的寫法，beta 是尺度），而且 `sd^2 = c * x`，例如 `y ~ normal(mu, sqrt(s2))`。條件分配是 InvGamma(alpha + n / 2, beta + Σ r² / (2 c))。先驗是 `half_t()` 的標準差、`half_t_var()` 的變異數也精確抽，用逆 Gamma 的混合。其他先驗的標準差（例如 `sigma ~ half_normal(1)`）用 MH。

還有三種情況：

- `X %*% beta` 的係數當成一個向量一起抽。
- `asymmetric_laplace()` 的資料多給一個潛在變數，就變成常態的列。
- 一題的斜率與難度高度相關，所以多一步把兩個一起提議。

其他區塊用 Metropolis–Hastings（`mh`）。提議在先驗支撐的 log 或 logit 尺度上，並加上 Jacobian。`gibbs(control = list(mh = "rw"))` 是隨機漫步，每個元素各自提議。燒入期每 50 次掃描調一次步長，目標接受率是 0.44。預設的 `mh = "newton"` 把同一個單位的元素（例如一題的斜率與切點）合在一起，從常態近似提議，曲率在燒入期學到。每 5 次掃描有一次改用隨機漫步。燒入期不到 200 次掃描時，全程用隨機漫步。

三種子宣告用同一個公式。每個元素的精確度與線性項，由子宣告的列加總：

| 子宣告 | 擴充變數 | 精確度加上 | 線性項加上 |
|---|---|---|---|
| logit（Pólya–Gamma） | ω ~ PG(n, η) | ω c1² | c1 (y − n/2 − ω c0) |
| probit（Albert–Chib） | z ~ N(η, 1)，截斷 | c1² | c1 (z − c0) |
| 常態或對數常態 | 不用 | c1² / s² | c1 (y − c0) / s² |

這裡 η = c0 + c1 x，x 是這一列讀到的元素。

## 模型

### 潛在類別、混合模型、二元屬性

類別變數（先驗是 `categorical(w)` 或 `bernoulli(p)`）規劃成 `discrete`，用列舉來抽。每個元素設成每一個可能的值，算先驗加上所有子宣告的對數概似，再照比例抽。這就是精確的條件分配，子宣告是什麼分配都可以。

類別變數常出現在別的參數的索引裡，例如 `p[item, cls[person]]` 或 `mu[z]`。這時一列讀到 `p` 的哪個元素，要看目前的類別。規劃器把這種子宣告標成動態，每次更新前用目前的類別重算。所以 `mu` 仍然是常態區塊，`s2` 仍然是逆 Gamma 區塊。

另外兩種共軛區塊：

- `dirichlet`：`w ~ dirichlet(alpha)`，而且讀到 `w` 的宣告都是 `categorical(w)`。條件分配是 Dirichlet(alpha + 各類人數)。寫成 `p ~ dirichlet(alpha, dim = J)` 時，每一列是一個機率向量，用 `categorical(p[item, ])` 或 `categorical(p[item, z[person], ])` 讀。
- `beta`：`p ~ beta(a, b)` 沒有截斷，而且讀到它的宣告都是 `bernoulli(p = p[...])` 或 `binomial`，機率就是這個元素本身。條件分配是 Beta(a + 答對數, b + 答錯數)。機率不是元素本身時用 MH，例如 `0.2 + 0.6 * g`。

測過的模型：

```r
# 潛在類別
lca <- jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N)
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})

# 常態混合
gmm <- jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N)
  x ~ normal(mu[z], sqrt(s2), observed = TRUE)
})

# 二元屬性（DINA 的骨架，猜測與失誤固定）
skeleton <- jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J))
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
})
```

`fit(g |> integrate_out(cls), ecm())` 把類別加總掉。`start` 要給各類不同的起始值。

### CFA 與多維能力

`multi_normal()` 的變數規劃成 `mvnormal`，每一列（每個人）是一個 D 維向量。讀到它的宣告可以是 logit、probit 或常態。每一列資料只能讀同一個人的元素，而且線性預測式在這個人的向量上是仿射：η = c0 + c′x_i。c 可以有好幾個非零元素，所以交叉負荷和多維 IRT（a1 θ1 + a2 θ2）都可以。c0 和 c 從式子讀出來。每個人的條件分配是多變量常態，Q_i = P0 + Σ h c c′，b_i = P0 m + Σ c t，h 與 t 是上表的項。

共變數矩陣有兩種共軛區塊：

- `invwishart`：`Phi ~ inv_wishart(nu, Sigma)`，而且讀到它的宣告都是 `multi_normal(..., cov = Phi)`，平均不含 Phi。條件分配是 IW(nu + n, Sigma + Σ (x − m)(x − m)′)。
- `wishart`：`P ~ wishart(nu, Sigma)` 加上 `multi_normal(..., prec = P)`。條件分配是 W(nu + n, (Sigma⁻¹ + Σ (x − m)(x − m)′)⁻¹)。

測過的 CFA：

```r
cfa <- jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
})
```

規劃的結果：`lam` 與 `nu` 是 normal，`psi` 是 invgamma，`Phi` 是 invwishart，`eta` 是 mvnormal。

要求最大概似，就把因素積分掉。下面每個因素有一題的負荷固定為 1（`mk`），和 lavaan 的作法相同，再和 `lavaan::cfa()` 比較。資料是模擬的：300 人、6 題、兩個因素、相關 0.5。

```r
set.seed(1)
N <- 300
J <- 6
fac <- rep(1:2, each = 3)                       # 第 1 到 3 題屬於因素 1，第 4 到 6 題屬於因素 2
eta_true <- matrix(rnorm(N * 2), N) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
lam_true <- rep(c(1, 0.8, 1.2), length.out = J)
nu_true <- seq(-0.5, 0.5, length.out = J)
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
y <- rnorm(N * J, nu_true[item] + lam_true[item] * eta_true[cbind(person, fac[item])], sqrt(0.4))
cfa_data <- list(y = y, person = person, item = item, fac = fac, N = N, J = J,
  zero = c(0, 0), I2 = diag(2), mk = c(1, 0, 0, 1, 0, 0))

cfa_ml <- jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]],
    sqrt(psi[item]), observed = TRUE)
})
fit_cfa <- fit(jaba_graph(cfa_ml, cfa_data) |> integrate_out(eta), ecm("ml", quadrature(5), control = list(tol = 1e-9)))
sprintf("%.3f", tail(fit_cfa$objective, 1))     # 邊際對數概似
#> [1] "-2398.621"

Y <- as.data.frame(matrix(y, N, J, dimnames = list(NULL, paste0("y", 1:6))))
fit_lavaan <- lavaan::cfa("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6", data = Y, meanstructure = TRUE)
sprintf("%.3f", lavaan::logLik(fit_lavaan))
#> [1] "-2398.621"
round(matrix(fit_cfa$values$Phi, 2), 3)         # 因素的共變數矩陣
#>       [,1]  [,2]
#> [1,] 0.972 0.493
#> [2,] 0.493 1.265
round(lavaan::lavInspect(fit_lavaan, "cov.lv"), 3)
#>       f1    f2
#> f1 0.972
#> f2 0.493 1.265
```

### 成長曲線與 SEM

成長曲線的個人截距與斜率寫成 `b ~ multi_normal(mu, cov = Phi, dim = N)`，`mu` 要估。`mu` 的先驗是常態，平均在 `mu` 上是仿射，所以條件分配是聯合常態：Q = 先驗精確度 + Σ C_i′ P_i C_i，b = Σ C_i′ P_i (b_i − c0_i)。元素彼此相關，所以整塊一起抽。`mu` 出現在共變數裡，或先驗有截斷時，規劃器會停下來說明。

```r
growth <- jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N)
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})
```

潛在迴歸（SEM 的結構部分）用一維常態寫：`eta1 ~ normal(0, sqrt(v1), dim = N)` 與 `eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)`。`beta` 與 `eta1` 是常態區塊，`v1` 與 `v2` 是逆 Gamma 區塊。

用 ECM 時，把成長因素積分掉。`mu` 的 CM 步用每個人的事後平均 E[b_i]。平均在 b 上是線性的，所以這一步是精確的。Phi 用節點權重下的二階動差。這裡用適應式求積。

SEM 的 `eta1` 與 `eta2` 都要積分掉時，ECM 把兩個一起積分，每個人有一個二維格點。節點的先驗權重是兩個先驗宣告的對數密度相加，會隨 `beta`、`v1`、`v2` 改變。每一列資料只能讀同一個人的積分變數。適應式格點用數值牛頓法找每個人的條件眾數與 Hessian，不需要共軛的形式。一維積分變數的先驗平均或標準差要估時（例如 `theta ~ normal(0, sigma)`），也走這條路。

### 認知診斷模型（DINA、G-DINA、高階 DINA）

同一列讀到一個人的 K 個屬性（`alpha[person, 1:K]`）時，規劃器把它們當成一個聯合離散區塊（`discrete_joint`）：

- Gibbs：每個人在 2^K 個剖面裡一次抽一個。
- ECM：2^K 個剖面就是節點。和連續的積分變數（高階 DINA 的 theta）一起用時，兩者組成乘積格點。

DINA 可以照 jaba.graph 的寫法直接用，因為：

- 確定性的宣告（`mastery <- prod(alpha[person, ]^Q[item, ])`）會代入讀它的式子。
- 切片索引 `alpha[person, ]` 每一列資料取一整列，`prod()` 與 `sum()` 逐列計算。
- `prob = m * plogis(a) + (1 - m) * plogis(b)` 裡的 `m` 只由離散變數與資料組成時，改寫成 `plogis(m * a + (1 - m) * b)`。`m` 是 0 或 1 時兩者相等。`m` 可能是其他值時會停下來。改寫後 `a` 與 `b` 是常態區塊。

驗證：DINA 與 G-DINA（logit，屬性獨立）的 ML 和 GDINA 套件一致。高階 DINA 和 GDINA 的高階 2PL 一致，GDINA 要設嚴格的收斂標準。

### 平滑曲線

年齡這類共變數，對反應、能力或速度的效果可能是彎的。jaba.graph 的 `smooth_basis()` 準備曲線的資料（P-spline）。曲線等於一條直線加上彎曲的部分，彎多少由資料決定。

```r
set.seed(1)
N <- 500
J <- 10
age <- round(runif(N, 6, 18), 1)
theta <- 0.8 * sin((age - 6) / 12 * 1.5 * pi) + rnorm(N)
person <- rep(1:N, J)
item <- rep(1:J, each = N)
y <- rbinom(N * J, 1, plogis(runif(J, 0.8, 1.8)[item] * theta[person] + rnorm(J)[item]))

sm <- smooth_basis(age)                                  # 每個人一個年齡
model_curve <- jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  d ~ normal(0, 2, dim = J)
  slope    ~ normal(0, 1)
  curve_sd ~ gamma(2, 2)                                 # 曲線離直線的典型距離
  w        ~ normal(0, curve_sd, dim = K)                # 彎曲的部分
  curve   <- slope * line + wiggle %*% w
  theta    ~ normal(curve, 1, dim = N)
  y        ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})
g_curve <- jaba_graph(model_curve, list(y = y, person = person, item = item, N = N, J = J,
  line = sm$line, wiggle = sm$wiggle, K = sm$K))
fit_curve <- fit(g_curve |> integrate_out(w, theta), ecm(integral = list(w = laplace(), theta = quadrature())))
band <- smooth_curve(fit_curve, sm)
print(head(band, 3), digits = 3)
#>      x  curve    se  lower upper
#> 1 6.00 -0.303 0.271 -0.833 0.227
#> 2 6.12 -0.255 0.247 -0.739 0.230
#> 3 6.24 -0.207 0.225 -0.648 0.234
matplot(band$x, band[c("curve", "lower", "upper")], type = "l", lty = c(1, 2, 2), col = 1, xlab = "age", ylab = "ability")
```

`smooth_curve()` 也可以用在 `gibbs()` 的抽樣，那裡的帶子寬一點。反應上的曲線、每組一條曲線、先驗怎麼選，見 `?smooth_basis`。完整的程式在 `inst/examples/smooth_curve.R`。

### 多類別題目（PCM、GPCM、TPPCM、GRM、NRM）

可以用 jaba.graph 的 `partial_credit()`（加上 `disc` 是 GPCM，`disc = a[item, ]` 是 TPPCM）、`ordered_logistic()` 與 `ordered_probit()`（GRM）、`categorical(logit = ...)`（NRM）。

- 一列讀到同一題的好幾個步驟（`d[item, ]`）時，以單位來更新。同一列讀到的元素是一個單位，也就是一題。Gibbs 一次提議每個單位的第 h 個元素（MH），ECM 逐座標走一維牛頓步。
- `|> fix(values)`：固定的元素不提議，也不移動。例如 NRM 的第一類固定為 0。固定的值不算先驗裡未知參數的資料。要算進去時寫 `fix(values, as_data = TRUE)`。每次估計都會印出用的是哪一種。
- `|> ordered(axis = )`：切點的起始值沒有遞增時，改成等距。違反順序時目標是 −Inf。模擬時沿 `axis` 排序。不支援 `tie()`。
- 選到的那一類的對數機率用 C++ 算（`.ordinal_loglik_nodes`）。NRM 的 logit 在 θ 上是仿射時，所有節點一次算完。
- NRM 的斜率全部是 0 時是鞍點，θ 不影響任何反應。預設的起始值會避開。自己給 `start` 時也要避開。
- TPPCM 的步驟斜率請加上 `lower = 0`。不加時斜率可能經過 0，步驟會發散。

### 條件最大概似與貝氏 CML

Rasch 家族是沒有 `disc` 的 `partial_credit()`，或 `bernoulli(logit = theta[person] - ...)`。`g |> condition_out(theta)` 以總分為條件，把能力消去。

- `ecm("ml")` 是 CML，標準誤來自資訊矩陣。
- `ecm("map")` 求條件概似乘上先驗的眾數。
- `gibbs()` 從同一個事後分配抽題目參數（逐元素 MH）。

步驟參數由模型算出，所以 RSM 與 LLTM 也可以。請用 `fix()` 固定一個題目參數。梯度與資訊矩陣用條件機率的公式（`src/cml.cpp`），最佳化用牛頓法。有缺答時，依作答型態分組。題數很多或難度相差極大時，同一組公式改用對數計算；概似仍無法使用時，`ecm()` 會停下並說明。

## 一次掃描的順序

1. 所有離散區塊。
2. Dirichlet 與 beta 區塊。
3. 所有 MH 區塊。目標是把擴充變數積分掉的精確條件分配。
4. 所有擴充變數。
5. 所有常態與多變量常態區塊。
6. 所有 Gamma、逆 Gamma、Wishart 與逆 Wishart 區塊。它們的子宣告是常態概似，不用擴充變數。
7. 群移動。把整個向量（例如 `theta`）平移或縮放，其他參數跟著改，概似不變。

擴充變數在 MH 之後才抽，不進入 MH 的接受率。所以這兩步合起來，對「區塊加上擴充變數」是合法的核，整次掃描保持事後分配不變。

## ECM

要積分掉的連續變數，放在 Gauss–Hermite 的節點上（Bock 與 Aitkin，1981）。

- 平均與標準差已知的一個常態變數：15 個節點，放在每個人的事後分配上。
- 其他的單一變數：固定的 61 個節點。某個人的事後分配很窄時會加密。
- 給定別的變數之後是常態的變數（例如給定能力的速度）：精確積分。
- `multi_normal()` 變數：乘積格點，預設每維 9 點，三維以上每維 5 點。節點是 m + A z，A A′ 是先驗共變數。

跑完會檢查格點，太疏時給警告。

因素共變數 Phi 要估時，節點的先驗權重是目前 Phi 下的多變量常態密度。Phi 的 CM 步是節點權重下的二階動差（McLachlan 與 Krishnan，2008，第 5.11 節的 E(a a′ | w)），ECM 仍然單調。這時預設用 `integral = quadrature()`，也就是每個人自己的節點：每個人的格點放在條件眾數上，寬度取那裡的曲率，重複到參數不再變動。

要積分掉的類別變數，節點就是它的每個可能值。節點的先驗權重是它的先驗（例如 `w`），每次 E 步重算。

兩種情況下，其他區塊都求邊際最大概似（`ecm("ml")`）或邊際事後眾數（`ecm("map")`）。沒有積分變數時，所有區塊一起求聯合事後眾數。

每一輪先算一次節點權重，再照計畫的順序更新各區塊。

- 常態區塊：logit 的子宣告用目前值的 Pólya–Gamma 平均 E[ω] = n tanh(η/2)/(2η) 做二次下界。這個下界在目前的值和 logistic 對數概似相切，所以這一步是 MM。probit 用 Albert–Chib 的潛在平均，是 EM。常態的子宣告是精確的二次式。解出來之後夾在截斷的界內。
- Gamma 區塊：期望目標在 x 上是 (shape − 1) log x − rate x，取眾數 (shape − 1) / rate（`ml` 是 shape / rate）。逆 Gamma 區塊取 rate / (shape + 1)（`ml` 是 rate / shape）。積分變數的子宣告用節點權重平均殘差平方，所以這一步是精確的 EM。
- Dirichlet 區塊：期望人數加上 alpha − 1（`ml` 不加），再正規化。這是精確的 M 步。
- Beta 區塊：(a − 1 + 期望答對數) / (a + b − 2 + 期望總數)（`ml` 是期望答對率）。
- 沒有積分的多變量常態區塊：用常態區塊的二次下界，每個人解 Q x = b。
- 逆 Wishart 區塊：(Sigma + S) / (nu + n + p + 1)（`ml` 是 S / n）。Wishart 區塊：(nu + n − p − 1) 乘上事後的尺度。
- MH 區塊：逐元素走牛頓步，期望目標上升才接受。每個 CM 步走幾步由 `cm_steps` 決定，預設 1 步。共用單位的區塊（一題的斜率與截距）走一步聯合牛頓。

每一步都讓期望目標上升，所以邊際目標不會下降。

預設用 SQUAREM 加速（Varadhan 與 Roland，2008）。把一輪 ECM 看成映射 F。從 x 先走兩步 F(x) 與 F(F(x))，再沿著兩步的差外插。外插在先驗支撐的無界尺度上做，所以不會跑出支撐。這個尺度是 log 或 logit，Dirichlet 用 log(w_k / w_K)，共變數矩陣用 Cholesky 對角的 log。外插之後再走一步，目標函數不低於兩步普通的 ECM 才採用，所以目標函數的軌跡仍然不會下降。它不需要微分。`control = list(accelerate = FALSE)` 是普通的 ECM。

預設會合併事後分配相同的人（`R/collapse.R`）。條件是只有一個一維的積分變數，而且一人一個單位。先驗可以因人而異（多群組、潛在迴歸）。

- 斜率已知，或所有題目共用一個斜率（Rasch、PCM）：總分是充分統計量。題目、先驗、總分都相同的人是一類，不管答對哪幾題。題目層的列也合併成「類 × 題 × 反應」，加上次數。
- 其他模型（2PL、GPCM、GRM、NRM）：只合併資料完全相同的人，和 mirt、TAM 相同。

E 步與目標函數每一類算一次，再乘上人數。結果和不合併相同，只差捨入誤差。`eap`、`psd` 與節點權重會展開回每個人，`fit$n_patterns` 是類的個數。其他模型（多維積分、列舉、bifactor、沒有兩個人相同）走一般的路徑。5000 人、5 題的 2PL 只有 32 種作答，一次擬合是 0.41 秒，不合併是 1.05 秒。

### 收斂與標準誤

起始值來自資料。`converged = TRUE` 表示步伐已經停下來，而且邊際對數概似（`"map"` 時加上先驗）在附近沒有可以再上升的方向。檢查沒通過時，擬合會從更好的點繼續，或用警告說出是哪些參數。概似仍然可能有好幾個極大值。換幾組 `start` 再跑就知道。

`vcov(f)` 與 `summary(f)` 用 Louis 資訊算標準誤。另外可以選 `method = "sandwich"`、`"xpd"`、`"hessian"`。估計值不是有限的元素給 `NA`，並有警告，例如完全分離，或每個人都答對的題目。和這種元素綁在一起的元素、共線的共變數，也給 `NA`。

### 邊界上的 ML

ML 沒有收斂時，`fit$drifting` 列出最後 20 輪步伐沒有等比縮小的元素。這通常表示解在邊界上，例如某題的猜測機率趨近 0。用 `ecm("map")` 加上弱先驗，就會正常收斂。

一題的機率趨近 0 時，ML 在 logit 尺度上沒有有限的極大值，EM 只以 1/k 的速度接近上確界。有三種處理方式。

- `ecm("map")`（預設）：弱先驗讓解回到內部。
- `control = list(bounds = list(guess = c(-9.21, 9.21)))`：有範圍的 ML（GDINA 把機率限制在 [1e-4, 1 − 1e-4]）。每 25 輪檢查一次漂移。漂移的元素直接跳到界上，目標函數沒有下降才接受。`fit$at_bounds` 列出停在界上的元素。這適合只有一個座標走向邊界的情況，例如 DINA 的猜測與失誤。G-DINA 的 logit 寫法有好幾個係數一起走（b0 → −∞、b1 → +∞），單一座標的界幫不上忙，請用 MAP。
- `newton = TRUE`（預設）：每 25 輪檢查一次漂移。在漂移元素的子空間對邊際目標取牛頓方向，沿著它把步長一路加倍，直到目標不再上升。幾個係數一起走向邊界時也適用。`fit$toward_boundary` 列出被推向邊界的元素。它們的估計值只表示「很大」，數字本身沒有意義。
- `newton = FALSE` 時只回報：`fit$drifting` 列出還在穩定移動的元素。

### 用抽樣比較模型

`loo::loo(s)` 與 `loo::waic(s)` 一次拿掉一個人。圖上要說哪個變數屬於人：從 `g |> integrate_out(theta)` 抽。每次抽樣都會把潛在變數積分掉，這樣才能比較潛在變數不同的模型（Merkle、Furr 與 Rabe-Hesketh，2019）。沒有 `integrate_out()` 時，一次拿掉一個作答。

## 速度

- ECM 的 E 步與常態區塊的 CM 步，一次算完所有節點。積分變數多一維給節點，`v[a, b]` 改寫成 `v[a, b, .q]`。結果和逐節點的迴圈相同（測試比到 1e-12）。不支援的式子會改用迴圈。
- 逐列的化簡（`prod(alpha[person, ]^Q[item, ])`）會快取，以讀到的變數值為鍵。輸入相同才重用，所以不會給錯的值。
- 形狀固定的算術用 C++（`src/nodes.cpp`）：logit 子宣告對常態區塊的 Pólya–Gamma 期望貢獻（事後權重小於 1e-14 的節點跳過），以及 logit 概似。式子本身仍由 R 求值。
- 預測式在積分變數上是線性時，常態、logit 與 `ordered_logistic()` 的列有自己的核心（`src/local.cpp`）。常態的列只需要這個人的節點的動差。logit 的列在預測式只動了不到 0.02 時，用上一次完整計算的展開式。放節點與標準誤的分數都用精確的導數。測試拿它們和一般的路徑比較。
- 抽樣器與分配的核心在只有標頭的 libjaba，套件裡有一份，在 `src/libjaba`。

下表是秒數，在 Apple M4（R 4.5.3、2 條執行緒）上跑兩次取較快的一次。當時電腦還在做別的事。資料是模擬的。RT 是 `inst/examples/rt_models.R` 的 `cross`，作答與時間，有能力與速度。

| 模型 | 人數 | 題數 | `ecm("ml")` | `vcov()` |
|---|---|---|---|---|
| 2PL | 1000 | 20 | 0.50 | 0.10 |
| 2PL | 5000 | 40 | 6.45 | 1.23 |
| GRM，4 類 | 1000 | 20 | 0.93 | 0.39 |
| PCM，4 類 | 1000 | 20 | 0.36 | 0.15 |
| RT | 500 | 10 | 0.95 | 0.17 |
| RT | 1000 | 20 | 2.47 | 0.68 |

時間與記憶體的基準：`bench/run.sh <library 路徑> <輸出 tsv>`。每個案例跑一個 Rscript，記錄秒數、R 堆積的最大用量（`gc()` 的 max used）與行程的最大常駐記憶體（`/usr/bin/time -l`）。請用乾淨的編譯：先刪掉 `src/*.o`。`devtools::load_all()` 留下的物件檔沒有最佳化，`R CMD INSTALL` 沿用它們會比較慢。

## 已經驗證的結果

這些數字由 `bench/readme_numbers.R` 印出，用 0.11.0 在 Apple M4（R 4.5.3、2 條執行緒）上測得。秒數只跑一次，當時電腦還在做別的事，請當成上限。模型與模擬資料在 `tests/testthat/helper-models.R`。

| 模型與資料 | 擬合 | 秒數 | 核對 |
|---|---|---|---|
| 2PL，200 人、8 題 | Gibbs 1500 次掃描 | 2.45 | |
| CFA，300 人、6 題、兩個因素 | Gibbs 600 次掃描 | 0.81 | |
| 2PL，500 人、10 題、41 個節點 | ECM，168 輪 | 0.67 | 最大梯度 1.5e-3，`optim()` 再往上爬 8.7e-8 |
| 同上 | SQUAREM，22 輪、40 步 ECM | 0.27 | 最大梯度 1.3e-3，`optim()` 再往上爬 1.7e-9 |
| 二維 2PL，81 個節點 | SQUAREM | 0.30 | 最大梯度 1.5e-4，`optim()` 再往上爬 4.9e-9 |
| LCA，200 人、6 題、2 類 | SQUAREM，8 輪、15 步 | 0.08 | `p` 和手寫的 EM 相差不到 3.6e-9 |
| CFA 的 ML，每個因素一題標記 | 適應式求積，每維 5 點 | 1.67 | 對數概似 −2398.6213，和 lavaan 相同 |
| 成長曲線，200 人、4 次 | 同上 | 0.82 | −1013.0896，和 lavaan 相同 |
| SEM，300 人、6 題 | 兩個因素一起積分 | 0.58 | −2270.7202，beta 0.5492，和 lavaan 相同 |

能力的標準差要估的 Rasch 模型，和 `lme4::glmer(nAGQ = 21)` 一致：

```r
set.seed(3)
N <- 300
J <- 8
theta_true <- rnorm(N, 0, 1.3)
b_true <- seq(-1.5, 1.5, length.out = J)
person <- rep(seq_len(N), J)
item <- rep(seq_len(J), each = N)
rasch_data <- list(y = rbinom(N * J, 1, plogis(theta_true[person] - b_true[item])),
  person = person, item = item, N = N, J = J)

rasch_sd <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sigma ~ gamma(2, 1)
  theta ~ normal(0, sigma, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
fit_rasch <- fit(jaba_graph(rasch_sd, rasch_data) |> integrate_out(theta), ecm("ml", control = list(tol = 1e-10)))
sprintf("%.4f", logLik(fit_rasch))
#> [1] "-1381.3505"
# glmer 在這裡警告它的梯度檢查沒通過（max|grad| = 0.015）
fit_glmer <- suppressWarnings(lme4::glmer(y ~ 0 + item + (1 | person), family = binomial, nAGQ = 21,
  data = data.frame(y = rasch_data$y, item = factor(item), person = factor(person))))
sprintf("%.4f", logLik(fit_glmer))
#> [1] "-1381.3507"
c(jaba = fit_rasch$values$sigma, glmer = sqrt(lme4::VarCorr(fit_glmer)$person[1]))   # theta 的標準差
#>     jaba    glmer
#> 1.247686 1.247829
```

抽樣器用 Geweke（2004）的檢定與模擬校準和先驗比對（`tests/testthat/`、`bench/sbc/`）。要跑比較久的測試，請設 `JABA_COND_LONG=true`。

## 測試

測試在 `tests/testthat/`。有些測試和其他套件比較（mirt、TAM、lavaan、lme4、GDINA 等），沒有裝那個套件時會略過。`JABA_COND_LONG=true` 加上比較久的測試。

## 目前的限制

- 一個變數只能由一個宣告定義。重複定義時 `jaba_graph()` 會停下來（`jaba_model: defined more than once`）。
- 混合模型的 ECM 要自己給不對稱的起始值，例如兩類的 `p` 一高一低。對稱的起始值會停在兩類完全相同的點（兩類的 LCA、150 人、6 題：兩類的 `p` 平均都是 0.44）。這時 `ecm()` 會給警告與 `converged = FALSE`，但不會自己換起始值。只有幾類相同時，警告會說是哪幾類。`gibbs()` 會把各鏈換到同一組標籤，前提是換標籤後事後分配不變（`align = TRUE`）。
- `gibbs()` 的鏈一條接一條跑，沒有平行。亂數起始點在模型起始值的附近，不保證每個眾數都有鏈。
- 不可識別的模型不會在擬合時被擋下。`summary()` 不給不可識別的元素標準誤，要自己看。
- 預設是乘積格點，節點數是每維點數的 D 次方，維度高時很大。bifactor 模型會自動降低維度。
- 不積分時，ECM 找的是聯合事後眾數，CFA 的 Phi 會縮向 0（N = 100 時對角大約是 0.03）。這是階層模型的聯合眾數本來就有的退化，不是邊際 ML。要估 Phi，就把因素積分掉。
- 適應式求積在階段之間換格點，目標函數就換成另一個數值近似，所以只有每個階段之內保證單調。類別變數沒有加總掉時，ECM 會停下來。
- 成長曲線與 SEM 用集中的參數化。先驗很模糊（例如 `mu ~ normal(0, 10)`）而人數很少時，平均和潛在變數一起移動，混合很慢。
- ML 的估計值不存在時（例如參數跑向邊界），SQUAREM 幫不上忙。外插大多被拒絕，每輪多花一步 ECM。

## 來源

抽樣器（Pólya–Gamma、截斷常態、反高斯等）在 `src/libjaba/rng.hpp`。Pólya–Gamma 抽樣器譯自 Julia 套件 PolyaGammaSamplers.jl（MIT），那個套件又跟著 BayesLogit。純 C++ 的 `pnorm` 與 `qnorm` 移植自 R 的 nmath。聲明在 [inst/COPYRIGHTS](inst/COPYRIGHTS)。

## 引用

還沒有論文。`citation("jaba.rcpp")` 給這個套件的引用格式：

```r
citation("jaba.rcpp")
#> To cite the jaba.rcpp package in publications use:
#>
#>   Tsai J (2026). _jaba.rcpp: Conditional Updates (Gibbs and ECM) Planned from the
#>   jaba.graph Graph_. R package version 0.12.0.
#>
#> A BibTeX entry for LaTeX users is
#>
#>   @Manual{,
#>     title = {{jaba.rcpp}: Conditional Updates (Gibbs and ECM) Planned from the jaba.graph Graph},
#>     author = {Jie-Wen Tsai},
#>     year = {2026},
#>     note = {R package version 0.12.0},
#>   }
```

## 授權

jaba 是自由軟體，以 GNU General Public License 第 3 版或之後的版本（GPL (>= 3)）釋出，全文見 [LICENSE.md](LICENSE.md)。Copyright (C) 2026 Jie-Wen Tsai。

`src/libjaba/` 有改寫自 R 的 nmath、PolyaGammaSamplers.jl 與 BayesLogit 的部分，聲明在 [inst/COPYRIGHTS](inst/COPYRIGHTS)。jaba 也呼叫 Rcpp、RcppArmadillo 與 RcppParallel，但不包含它們。
