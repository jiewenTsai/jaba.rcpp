# jaba

[English](README.md) | 繁體中文

jaba 讀 `jaba_model()` 寫的模型，替每個參數區塊決定怎麼更新，再用同一份計畫跑 Gibbs 抽樣、ECM 或變分推論。你只要寫模型，不用手推全條件分配。

版本：0.11.0。各版本的變動見 [NEWS.md](NEWS.md)。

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
| `quadrature()` 變數、積分變數 | 用數值積分消去的連續潛在變數或隨機效果：IRT 的能力、CFA 的因素、混合模型的隨機效果 |
| `enumerate()` 變數 | 加總消去的離散潛在變數，例如潛在類別 |
| 節點 | 求積點 |
| 單位 | 帶著潛在變數的層級：人、受試者、群 |
| `prior = "ml"` | 邊際最大概似，和 mirt、lavaan、lme4 相同 |
| `prior = "map"` | 事後眾數，目標函數包含參數的先驗 |
| ECM、CM 步 | M 步拆成一個區塊一步的 EM |
| `eap`、`psd` | 一個人的潛在變數的事後平均與事後標準差 |
| `collapse` | 在 `cond_ecm()` 是把作答相同的人合併計算。在 `cond_gibbs()` 是先把潛在變數積分掉，再抽參數 |
| 步驟、回呼、`ctx` | 仿 luz 套件：一輪裡有名字的一步、在固定時間點呼叫的函數、存目前狀態的物件 |

## 安裝

需要 R 4.4 以上和 C++ 編譯器（Windows 用 Rtools）。

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba")
```

這一行也會裝好 jaba.ir（模型語言）和 libjaba（C++ 標頭）。

## 相關套件

| 套件 | 做什麼 |
|---|---|
| jaba.ir | 模型語言 `jaba_model()`、圖的中間表示、參數轉換、宣告層級的圖計畫。其他套件都讀它 |
| jaba.rtmb | RTMB 引擎。每個未知數各用自己的積分方法（求積、格點、加總、Laplace），外層用 ML、ELGM 或 MCMC |
| jaba.torch | R torch 引擎。把模型寫成 lumos 的函數模型，做 MML、MAP、Laplace、變分與抽樣 |
| lumos | jaba.torch 的底層：float64 的 torch 原語、雙射、求積與批次引擎 |
| jaba | 這個套件。從圖規劃條件更新，跑 Gibbs 與 ECM，核心是 C++ |
| jaba.code | 把 jaba 的抽樣器或 ECM 寫成純 R 程式。訊息圖與規則可以逐條改 |
| libjaba | jaba 連結的 C++ 標頭（Pólya–Gamma、截斷常態、次序反應、初等對稱函數） |
| [jw.tutor](https://github.com/jiewenTsai/jw.tutor) | jaba 的中文與英文教學 |

## 開始使用

這份文件的程式可以從頭到尾在同一個 R 裡跑完。這裡的資料是模擬的 2PL（200 人、8 題），長格式，一列一個作答。

```r
library(jaba.ir)
library(jaba)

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
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

cm <- cond_model(model, data)
plan <- cond_plan(cm)
plan
#> jaba plan: one block per variable
#> block    n  support      children   update
#> a        8  (0, Inf)     y (logit)  normal
#> b        8  (-Inf, Inf)  y (logit)  normal
#> theta  200  (-Inf, Inf)  y (logit)  normal
#> together: a + b (one proposal per item, before their own draws)

fit_ecm <- cond_ecm(cm, plan)                   # 事後眾數，能力已經積分掉
fit_ecm
#> jaba ECM (map): 16 iterations, converged = TRUE, objective = -904.468572
#> Nodes: theta 15; placed for every person, 2 times
#> SQUAREM: 30 ECM steps, 14 of 14 extrapolations accepted
#> E-step on 80 response patterns of 200 persons
print(summary(fit_ecm), digits = 3)             # 估計值、標準誤、區間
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
logLik(fit_ecm)
#> 'log Lik.' -887.9257 (df=16)
AIC(fit_ecm)
#> [1] 1807.851

fit_gibbs <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000)
print(head(summary(fit_gibbs), 4), digits = 3)  # 事後平均、標準差、分位數、ess、rhat
#> par    mean     sd   q2.5    q50  q97.5      ess   rhat
#> a[1]  1.347  0.315  0.814  1.318  2.016  545.933  1.001
#> a[2]  0.784  0.185  0.460  0.768  1.175  815.490  1.002
#> a[3]  1.408  0.277  0.885  1.400  1.993  579.643  1.001
#> a[4]  1.577  0.303  1.031  1.561  2.225  622.075  1.002
```

`cond_ecm()` 的結果可以用 `coef()`、`vcov()`、`confint()`、`logLik()`、`nobs()`、`AIC()`、`BIC()`、`anova()`、`summary()` 和 `plot()`。

`prior = "map"` 是預設，求事後眾數。這時 `logLik()` 是眾數上的對數概似，不含先驗，`AIC()` 與 `BIC()` 用它計算。`prior = "ml"` 只最大化概似。這份資料的第二題幾乎和能力無關，最大概似給它很極端的難度：

```r
fit_ml <- cond_ecm(cm, plan, prior = "ml")
c(map = coef(fit_ecm)[["b[2]"]], ml = coef(fit_ml)[["b[2]"]])
#>      map       ml
#> 2.734537 5.509149
c(map = AIC(fit_ecm), ml = AIC(fit_ml))
#>      map       ml
#> 1807.851 1804.431
```

`cond_gibbs(cm, init = fit_ecm)` 讓鏈從一個擬合出發。`cond_cavi(cm)` 給快速的近似和對數證據的一個下界。它的標準差偏小；`summary(fit, method = "lr")` 給比較好的標準差。

### 跑幾條鏈

`cond_gibbs()` 預設跑一條鏈。這時 `summary()` 的 `rhat` 比較這條鏈的前半和後半。它看得出鏈還在漂移，看不出鏈卡在其中一個眾數。要檢查後者，就跑幾條鏈。每條鏈從不同的亂數點出發，也可以用 `init` 指定。

```r
fit_4 <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000, chains = 4)
max(summary(fit_4)$rhat)
#> [1] 1.002078
cond_convergence(fit_4)                         # 秩轉換的 R-hat 與有效樣本數
#> Convergence: 4 chains, 8000 draws; effective draws >= 400, R-hat <= 1.01
#> check    n  ess_ok  rhat_ok   min_ess  max_rhat  passed
#> a        8   1.000    1.000  2097.422     1.002  TRUE
#> b        8   1.000    1.000  3635.122     1.001  TRUE
#> theta  200   1.000    1.000  4293.438     1.002  TRUE
#> Worst elements:
#> par        ess_bulk  ess_tail   rhat
#> a[2]       3158.546  3599.196  1.002
#> theta[75]  4359.068  6573.321  1.002
#> a[4]       2097.422  4194.728  1.001
#> a[8]       2145.112  3993.528  1.002
#> a[6]       2511.614  3993.835  1.002
#> All checks passed
```

有幾條鏈時，每條鏈切成兩半，`rhat` 比較所有的半段。下面是兩類的潛在類別模型（200 人、6 題）。兩條鏈的起始值把類別標籤對調。

```r
set.seed(1)
N <- 200
J <- 6
K <- 2
p_true <- matrix(runif(J * K), J, K)
p_true[, 1] <- seq(0.15, 0.35, length.out = J)
p_true[, 2] <- seq(0.85, 0.65, length.out = J)
cls_true <- sample(K, N, replace = TRUE, prob = c(0.6, 0.4))
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
lca_data <- list(y = rbinom(N * J, 1, p_true[cbind(item, cls_true[person])]),
  person = person, item = item, N = N, J = J, K = K)

lca <- jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})
cm_lca <- cond_model(lca, lca_data)

init_1 <- cm_lca$values
init_1$p <- matrix(rep(c(0.2, 0.8), each = J), J, K)
init_2 <- cm_lca$values
init_2$p <- matrix(rep(c(0.8, 0.2), each = J), J, K)

set.seed(1)
one <- cond_gibbs(cm_lca, n_iter = 1000, n_burn = 500, init = init_1, monitor = c("w", "p"))
max(summary(one)$rhat)
#> [1] 1.002416
two <- cond_gibbs(cm_lca, n_iter = 1000, n_burn = 500, init = list(init_1, init_2),
  monitor = c("w", "p"), chains = 2)
max(summary(two)$rhat)
#> [1] 8.974446
```

只看一條鏈，看不出問題。兩條一起看，就知道它們停在不同的眾數。`summary()` 的 `rhat` 與 `ess` 沒有做秩轉換，和 `posterior::rhat_basic()` 相同。`cond_convergence()` 與 `summary(draws, diagnostics = "rank")` 有做。鏈是一條接一條跑的，沒有平行。`cond_continue(draws)` 可以接著多跑幾輪。

## 函數

| 工作 | 函數 | 說明 |
|---|---|---|
| 資料 | `cond_data()`、`rt_design()` | 把資料框（一人一列，或一人一題一列）變成模型要的資料，並檢查編碼 |
| 現成的模型 | `rt_model()`、`rt_priors()` | 作答與作答時間的模型，寫成一般的模型程式碼 |
| 建模型 | `cond_model()`、`cond_support()` | 讀 jaba.ir 的模型與資料，檢查觀測值，建好宣告的圖。`cond_support()` 列出引擎能算什麼 |
| 規劃 | `cond_plan()` | 每個區塊一列：支撐、讀到它的宣告、更新方式。`joint`、`marginalize`、`cut` 改變哪些區塊一起抽 |
| Gibbs 抽樣 | `cond_gibbs()`、`cond_continue()`、`cond_convergence()` | logit 用 Pólya–Gamma 擴充，probit 用 Albert–Chib，共軛區塊精確抽，其餘用 MH。`collapse = TRUE` 先把能力積分掉再抽 |
| ECM | `cond_ecm()` | 用 Gauss–Hermite 求積，求事後眾數或邊際最大概似。有 SQUAREM 加速，會離開鞍點 |
| 直接最大化 | `cond_newton()` | 同一個目標函數，改用牛頓法。它不用 ECM 的步驟，可以拿來核對 |
| 變分推論 | `cond_cavi()`、`cond_check_cavi()` | 快速的近似，給對數證據的一個下界。有類別的模型也可以，會從好幾組起始值跑。`method = "lr"` 給線性回應的標準差 |
| 同一個模型、幾個常數 | `cond_fit_set()` | 每個值估一次，例如每個分位數 |
| 標準誤 | `cond_se()` | Louis 資訊、數值 Hessian、外積或 sandwich，加上 delta 法 |
| 個人的結果 | `cond_scores()`、`cond_reliability()`、`cond_person_fit()`、`cond_preknowledge()` | 個人分數與標準誤、信度、作答時間的個人適配、題目是否事先外洩的檢定 |
| 比較模型 | `cond_fit_indices()`、`cond_marginal_loglik()`、`anova()` | DIC、WAIC、LOO，用把人積分掉的概似計算。ECM 之後有 `AIC` 與 `BIC`，有先驗時也有 |
| 檢定與參數的函數 | `anova()`、`cond_score_test()`、`cond_lm_test()`、`cond_derived()` | 概似比檢定、參數會不會隨人的變數改變、模型要不要多一項、參數的函數 |
| 條件最大概似 | `cond_model(..., cml = "theta")` | Rasch 家族的 CML 與貝氏 CML |
| 模擬 | `cond_simulate()`、`cond_recovery()`、`cond_simstudy()` | 從真值產生資料、和真值比較、重複很多次 |
| 看步驟、換步驟 | `cond_setup()`、`cond_steps()`、`set_step()`、`add_step()`、`order_steps()`、`add_move()`、`cond_fit()`、`cond_callback()` | 仿 luz：演算法是一串有名字的步驟，可以換掉一步，也可以掛回呼 |
| 寫步驟的零件 | `cond_draw_*()`、`cond_step_mala()`、`cond_gradient()`、`cond_log_conditional()`、`cond_nodes()`、`cond_node_weights()`、`cond_expected_pg()`、`cond_artificial_data()`、`cond_item_step()` | 抽樣、梯度、試題反應模型的 E 步與 M 步 |
| 檢查 | `cond_check_conditionals()`、`cond_geweke()`、`cond_sbc()`、`cond_check_ecm()`、`cond_check_mixing()`、`cond_check_grid()` | 通用的檢查，規劃得出來的模型都能跑 |
| 式子與圖 | `cond_equations()`、`cond_mermaid()`、`cond_dot()`、`plot()` | 模型的數學式（Unicode 或 LaTeX）。模型的 DAG、道德圖或計畫，輸出 Mermaid、Graphviz DOT 或 base R 圖 |
| 自訂分配 | `cond_distribution()` | 登記自己的對數密度 |

另外兩件事在套件 jaba.code。`cond_code()` 把抽樣器或 ECM 寫成可以讀、可以改的純 R 程式。`cond_messages()` 與 `cond_rules()` 是訊息圖與規則。

支援的模型：IRT（2PL、probit、PCM、GPCM、GRM、NRM、TPPCM）、多群組、bifactor、潛在類別與混合模型、認知診斷模型、CFA、成長曲線與 SEM、作答時間模型、平滑曲線、貝氏 lasso、尖峰與厚板先驗。大部分見下面各節。多群組、bifactor、lasso、尖峰與厚板沒有專節，模型在 `tests/testthat/`（`test-start.R`、`test-bifactor.R`、`test-lasso.R`、`test-spikeslab.R`）。

## 作答與作答時間

`rt_model()` 寫五種模型：

- `"irt"`：只有作答。
- `"null"`：作答與對數常態的時間。
- `"latreg"`：能力與速度有共變數。
- `"latent"`：速度對能力做迴歸。
- `"cross"`：能力影響每一題的對數時間。

`quantile =` 把對數常態的時間換成分位數模型。結果是模型程式碼，可以印出來，也可以改。

```r
set.seed(1)
rt_data <- cond_simulate(rt_model("null"), rt_design(300, 6), at = list(a = 1.2, b = c(-1, -0.5, 0, 0, 0.5, 1),
  lambda = 3.5, sigma2 = 0.25, cc = 0.3, v = 0.2))
fit_rt <- cond_ecm(cond_model(rt_model("null"), rt_data))
print(head(as.data.frame(summary(fit_rt), wide = TRUE), 3), digits = 2)
#>    index    a a_se     b b_se lambda lambda_se sigma2 sigma2_se
#> 1 item01 1.15 0.25 -1.21 0.23    3.5     0.044   0.27     0.026
#> 2 item02 0.81 0.20 -0.77 0.22    3.5     0.044   0.29     0.027
#> 3 item03 1.26 0.26  0.22 0.12    3.5     0.043   0.24     0.023
cond_derived(fit_rt)
#> Derived quantities (delta method, 95% intervals)
#> par                estimate     se  lower  upper
#> var_speed             0.304  0.028  0.253  0.365
#> cor_ability_speed     0.547  0.067  0.403  0.665
```

中文與英文的教學在套件 [jw.tutor](https://github.com/jiewenTsai/jw.tutor)。`inst/examples/` 有完整的程式：testlet 模型、多個向度的能力與時間、測驗中會變的速度、條件相依、個人適配、題目事先外洩。

## 規劃器怎麼決定

每個要估的變數是一個區塊。同時符合三個條件，就用精確的常態抽樣（`normal`）：

1. 先驗是常態，可以截斷。
2. 讀到它的宣告都是 logit、probit 或常態概似。
3. 它在線性預測式裡是一次式，而且不出現在尺度參數裡。

第 3 點用數值檢查。規劃器把區塊設成 0、1 和亂數，在其他變數的兩組亂數狀態下各算一次線性預測式。每次都等於 `c0 + c1 * x`（誤差小於 1e-8）才算通過。所以 2PL 的 `a`、`b`、`theta` 都是常態區塊，`theta / s` 裡的 `s` 不是。

精確度區塊用精確的 Gamma 抽樣（`gamma`）。條件有三個：先驗是沒有截斷的 `gamma(alpha, beta)`；讀到它的宣告都是常態或對數常態概似，平均不含這個區塊；精確度 `1 / sd^2` 等於 `c * x`，`c` 不含這個區塊。例如 `y ~ normal(mu, 1 / sqrt(tau))`，或階層的 `beta ~ normal(0, 1 / sqrt(phi))`。這也用數值檢查。條件分配是 Gamma(alpha + n / 2, beta + Σ c r² / 2)，r 是反應減平均。

變異數區塊用精確的逆 Gamma 抽樣（`invgamma`）。條件相同，先驗換成 `inv_gamma(alpha, beta)`（Stan 的寫法，beta 是尺度），而且 `sd^2 = c * x`，例如 `y ~ normal(mu, sqrt(s2))`。條件分配是 InvGamma(alpha + n / 2, beta + Σ r² / (2 c))。先驗是 `half_t()` 的標準差、`half_t_var()` 的變異數也精確抽，用逆 Gamma 的混合。其他先驗的標準差（例如 `sigma ~ half_normal(1)`）用 MH。

還有三種情況：

- `X %*% beta` 的係數當成一個向量一起抽。
- `asymmetric_laplace()` 的資料多給一個潛在變數，就變成常態的列。
- 一題的斜率與難度高度相關，所以多一步把兩個一起提議。

其他區塊用 Metropolis–Hastings（`mh`）。提議在先驗支撐的 log 或 logit 尺度上，並加上 Jacobian。`cond_gibbs(mh = "rw")` 是隨機漫步，每個元素各自提議。燒入期每 50 次掃描調一次步長，目標接受率是 0.44。預設的 `mh = "newton"` 把同一個單位的元素（例如一題的斜率與切點）合在一起，從常態近似提議，曲率在燒入期學到。每 5 次掃描有一次改用隨機漫步。燒入期不到 200 次掃描時，全程用隨機漫步。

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
- `beta`：`p ~ beta(a, b)` 沒有截斷，而且讀到它的宣告都是 `bernoulli(p = p[...])` 或 `binomial`，機率就是這個元素本身（用數值檢查）。條件分配是 Beta(a + 答對數, b + 答錯數)。機率不是元素本身時用 MH，例如 `0.2 + 0.6 * g`。

測過的模型（潛在類別模型就是上面的 `lca`）：

```r
# 常態混合
gmm <- jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N) |> enumerate()
  x ~ normal(mu[z], sqrt(s2), observed = TRUE)
})

# 二元屬性（DINA 的骨架，猜測與失誤固定）
skeleton <- jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J)) |> enumerate()
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
})
```

### CFA 與多維能力

`multi_normal()` 的變數規劃成 `mvnormal`，每一列（每個人）是一個 D 維向量。讀到它的宣告可以是 logit、probit 或常態。每一列資料只能讀同一個人的元素，而且線性預測式在這個人的向量上是仿射：η = c0 + c′x_i。c 可以有好幾個非零元素，所以交叉負荷和多維 IRT（a1 θ1 + a2 θ2）都可以。c0 和 c 用數值求，再用亂數檢查。每個人的條件分配是多變量常態，Q_i = P0 + Σ h c c′，b_i = P0 m + Σ c t，h 與 t 是上表的項。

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

要求最大概似，就把因素標上 `|> quadrature()`。下面每個因素有一題的負荷固定為 1（`mk`），和 lavaan 的作法相同，再和 `lavaan::cfa()` 比較。資料是模擬的：300 人、6 題、兩個因素、相關 0.5。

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
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]],
    sqrt(psi[item]), observed = TRUE)
})
fit_cfa <- cond_ecm(cond_model(cfa_ml, cfa_data), prior = "ml", tol = 1e-9, n_nodes = 5)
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

成長曲線的個人截距與斜率寫成 `b ~ multi_normal(mu, cov = Phi, dim = N)`，`mu` 要估。`mu` 的先驗是常態，平均在 `mu` 上是仿射（用數值檢查），所以條件分配是聯合常態：Q = 先驗精確度 + Σ C_i′ P_i C_i，b = Σ C_i′ P_i (b_i − c0_i)。元素彼此相關，所以整塊一起抽。`mu` 出現在共變數裡，或先驗有截斷時，規劃器會停下來說明。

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

用 ECM 時，成長因素標上 `|> quadrature()`。`mu` 的 CM 步用每個人的事後平均 E[b_i]。平均在 b 上是線性的，所以這一步是精確的。Phi 用節點權重下的二階動差。這裡用適應式求積。

SEM 的 `eta1` 與 `eta2` 都標 `|> quadrature()` 時，ECM 把兩個一起積分，每個人有一個二維格點。節點的先驗權重是兩個先驗宣告的對數密度相加，會隨 `beta`、`v1`、`v2` 改變。每一列資料只能讀同一個人的積分變數。適應式格點用數值牛頓法找每個人的條件眾數與 Hessian，不需要共軛的形式。一維 `quadrature()` 變數的先驗平均或標準差要估時（例如 `theta ~ normal(0, sigma)`），也走這條路。

### 認知診斷模型（DINA、G-DINA、高階 DINA）

同一列讀到一個人的 K 個屬性（`alpha[person, 1:K]`）時，規劃器把它們當成一個聯合離散區塊（`discrete_joint`）：

- Gibbs：每個人在 2^K 個剖面裡一次抽一個。
- ECM：2^K 個剖面就是節點。和連續的 `quadrature()` 變數（高階 DINA 的 theta）一起用時，兩者組成乘積格點。

DINA 可以照 jaba.ir 的寫法直接用，因為：

- 確定性的宣告（`mastery <- prod(alpha[person, ]^Q[item, ])`）會代入讀它的式子。
- 切片索引 `alpha[person, ]` 每一列資料取一整列，`prod()` 與 `sum()` 逐列計算。
- `prob = m * plogis(a) + (1 - m) * plogis(b)` 裡的 `m` 只由離散變數與資料組成時，改寫成 `plogis(m * a + (1 - m) * b)`。`m` 是 0 或 1 時兩者相等。編譯後會檢查 `m` 真的只有 0 與 1，不是就停下來。改寫後 `a` 與 `b` 是常態區塊。

驗證：DINA 與 G-DINA（logit，屬性獨立）的 ML 和 GDINA 套件一致。高階 DINA 和 GDINA 的高階 2PL 一致，GDINA 要設嚴格的收斂標準。

### 平滑曲線

年齡這類共變數，對反應、能力或速度的效果可能是彎的。jaba.ir 的 `smooth_basis()` 準備曲線的資料（P-spline）。曲線等於一條直線加上彎曲的部分，彎多少由資料決定。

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
  w        ~ normal(0, curve_sd, dim = K) |> laplace()   # 彎曲的部分，積分掉
  curve   <- slope * line + wiggle %*% w
  theta    ~ normal(curve, 1, dim = N) |> quadrature()
  y        ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})
cm_curve <- cond_model(model_curve, list(y = y, person = person, item = item, N = N, J = J,
  line = sm$line, wiggle = sm$wiggle, K = sm$K))
fit_curve <- cond_ecm(cm_curve)
band <- smooth_curve(fit_curve, sm)
print(head(band, 3), digits = 3)
#>      x  curve    se  lower upper
#> 1 6.00 -0.303 0.270 -0.832 0.227
#> 2 6.12 -0.254 0.247 -0.738 0.230
#> 3 6.24 -0.206 0.225 -0.647 0.234
matplot(band$x, band[c("curve", "lower", "upper")], type = "l", lty = c(1, 2, 2), col = 1, xlab = "age", ylab = "ability")
```

`smooth_curve()` 也可以用在 `cond_gibbs()` 的抽樣，那裡的帶子寬一點。反應上的曲線、每組一條曲線、先驗怎麼選，見 `?smooth_basis`。完整的程式在 `inst/examples/smooth_curve.R`。

### 多類別題目（PCM、GPCM、TPPCM、GRM、NRM）

可以用 jaba.ir 的 `partial_credit()`（加上 `disc` 是 GPCM，`disc = a[item, ]` 是 TPPCM）、`ordered_logistic()` 與 `ordered_probit()`（GRM）、`categorical(logit = ...)`（NRM）。

- 一列讀到同一題的好幾個步驟（`d[item, ]`）時，以單位來更新。同一列讀到的元素是一個單位，也就是一題。Gibbs 一次提議每個單位的第 h 個元素（MH），ECM 逐座標走一維牛頓步。
- `|> fix(values)`：固定的元素不提議，也不移動。例如 NRM 的第一類固定為 0。固定的值不算先驗裡未知參數的資料。要算進去時寫 `fix(values, as_data = TRUE)`。每次估計都會印出用的是哪一種。
- `|> ordered(axis = )`：切點的起始值沒有遞增時，改成等距。違反順序時目標是 −Inf。模擬時沿 `axis` 排序。不支援 `tie()`。
- 選到的那一類的對數機率用 C++ 算（`.ordinal_loglik_nodes`）。NRM 的 logit 在 θ 上是仿射時，所有節點一次算完。
- NRM 的斜率全部是 0 時是鞍點，θ 不影響任何反應。預設的起始值會避開。自己給 `init` 時也要避開。
- TPPCM 的步驟斜率請加上 `lower = 0`。不加時斜率可能經過 0，步驟會發散。

### 條件最大概似與貝氏 CML

Rasch 家族是沒有 `disc` 的 `partial_credit()`，或 `bernoulli(logit = theta[person] - ...)`。`cond_model(..., cml = "theta")` 以總分為條件，把能力消去。

- `cond_ecm(prior = "ml")` 是 CML，標準誤來自資訊矩陣。
- `prior = "map"` 求條件概似乘上先驗的眾數。
- `cond_gibbs()` 從同一個事後分配抽題目參數（逐元素 MH）。

步驟參數由模型算出，所以 RSM 與 LLTM 也可以。請用 `fix()` 固定一個題目參數。梯度與資訊矩陣用條件機率的公式（`src/cml.cpp`），最佳化用牛頓法。有缺答時，依作答型態分組。難度的範圍極大時，改用對數尺度與數值差分。

## 一次掃描的順序

1. 所有離散區塊。
2. Dirichlet 與 beta 區塊。
3. 所有 MH 區塊。目標是把擴充變數積分掉的精確條件分配。
4. 所有擴充變數。
5. 所有常態與多變量常態區塊。
6. 所有 Gamma、逆 Gamma、Wishart 與逆 Wishart 區塊。它們的子宣告是常態概似，不用擴充變數。
7. 群移動（預設 `moves = TRUE`）。把整個向量（例如 `theta`）平移或縮放，其他參數跟著改，概似不變。

擴充變數在 MH 之後才抽，不進入 MH 的接受率。所以這兩步合起來，對「區塊加上擴充變數」是合法的核，整次掃描保持事後分配不變。

## ECM

標上 `|> quadrature()` 的變數，用 Gauss–Hermite 求積積分掉（Bock 與 Aitkin，1981）。

- 平均與標準差已知的一個常態變數：15 個節點，放在每個人的事後分配上。
- 其他的單一變數：固定的 61 個節點。某個人的事後分配很窄時會加密。
- 給定別的變數之後是常態的變數（例如給定能力的速度）：精確積分。
- `multi_normal()` 變數：乘積格點，預設每維 9 點，三維以上每維 5 點。節點是 m + A z，A A′ 是先驗共變數。

跑完會檢查格點，太疏時給警告。

因素共變數 Phi 要估時，節點的先驗權重是目前 Phi 下的多變量常態密度。Phi 的 CM 步是節點權重下的二階動差（McLachlan 與 Krishnan，2008，第 5.11 節的 E(a a′ | w)），ECM 仍然單調。這時預設用適應式求積（`adaptive`）：每個人的格點放在條件眾數上，寬度取那裡的曲率，重複到參數不再變動。

標上 `|> enumerate()` 的類別變數，節點就是它的每個可能值。節點的先驗權重是它的先驗（例如 `w`），每次 E 步重算。

兩種情況下，其他區塊都求邊際最大概似（`prior = "ml"`）或邊際事後眾數（`prior = "map"`）。沒有積分變數時，所有區塊一起求聯合事後眾數。

每一輪先算一次節點權重，再照計畫的順序更新各區塊。

- 常態區塊：logit 的子宣告用目前值的 Pólya–Gamma 平均 E[ω] = n tanh(η/2)/(2η) 做二次下界。這個下界在目前的值和 logistic 對數概似相切，所以這一步是 MM。probit 用 Albert–Chib 的潛在平均，是 EM。常態的子宣告是精確的二次式。解出來之後夾在截斷的界內。
- Gamma 區塊：期望目標在 x 上是 (shape − 1) log x − rate x，取眾數 (shape − 1) / rate（`ml` 是 shape / rate）。逆 Gamma 區塊取 rate / (shape + 1)（`ml` 是 rate / shape）。積分變數的子宣告用節點權重平均殘差平方，所以這一步是精確的 EM。
- Dirichlet 區塊：期望人數加上 alpha − 1（`ml` 不加），再正規化。這是精確的 M 步。
- Beta 區塊：(a − 1 + 期望答對數) / (a + b − 2 + 期望總數)（`ml` 是期望答對率）。
- 沒有積分的多變量常態區塊：用常態區塊的二次下界，每個人解 Q x = b。
- 逆 Wishart 區塊：(Sigma + S) / (nu + n + p + 1)（`ml` 是 S / n）。Wishart 區塊：(nu + n − p − 1) 乘上事後的尺度。
- MH 區塊：逐元素走牛頓步，期望目標上升才接受。每個 CM 步走幾步由 `cm_steps` 決定，預設 1 步。共用單位的區塊（一題的斜率與截距）走一步聯合牛頓。

每一步都讓期望目標上升，所以邊際目標不會下降。`cond_check_ecm()` 會檢查。

預設用 SQUAREM 加速（Varadhan 與 Roland，2008，`accelerate = TRUE`）。把一輪 ECM 看成映射 F。從 x 先走兩步 F(x) 與 F(F(x))，再沿著兩步的差外插。外插在先驗支撐的無界尺度上做，所以不會跑出支撐。這個尺度是 log 或 logit，Dirichlet 用 log(w_k / w_K)，共變數矩陣用 Cholesky 對角的 log。外插之後再走一步，目標函數不低於兩步普通的 ECM 才採用，所以目標函數的軌跡仍然不會下降。它不需要微分。`accelerate = FALSE` 是普通的 ECM。

預設會合併事後分配相同的人（`collapse = TRUE`，`R/collapse.R`）。條件是只有一個一維的積分變數，而且一人一個單位。先驗可以因人而異（多群組、潛在迴歸）。

- 斜率已知，或所有題目共用一個斜率（Rasch、PCM）：總分是充分統計量。題目、先驗、總分都相同的人是一類，不管答對哪幾題。題目層的列也合併成「類 × 題 × 反應」，加上次數。
- 其他模型（2PL、GPCM、GRM、NRM）：只合併資料完全相同的人，和 mirt、TAM 相同。

E 步與目標函數每一類算一次，再乘上人數。結果和不合併相同，只差捨入誤差。`eap`、`psd` 與節點權重會展開回每個人，`fit$n_patterns` 是類的個數。其他模型（多維積分、列舉、bifactor、沒有兩個人相同）走一般的路徑。5000 人、5 題的 2PL 只有 32 種作答，一次擬合是 0.41 秒，不合併是 1.05 秒。

### 收斂與標準誤

起始值來自資料。`converged = TRUE` 表示步伐已經停下來，而且邊際對數概似（`"map"` 時加上先驗）在附近沒有可以再上升的方向。檢查沒通過時，擬合會從更好的點繼續，或用警告說出是哪些參數。概似仍然可能有好幾個極大值。`cond_check_ecm(fit)` 會從隨機的起始值再跑幾次。

`cond_se(fit)` 用 Louis 資訊算標準誤。另外可以選 `method = "sandwich"`、`"xpd"`、`"hessian"`。估計值不是有限的元素給 `NA`，並有警告，例如完全分離，或每個人都答對的題目。和這種元素綁在一起的元素、共線的共變數，也給 `NA`。

### 邊界上的 ML

ML 沒有收斂時，`fit$drifting` 列出最後 20 輪步伐沒有等比縮小的元素。這通常表示解在邊界上，例如某題的猜測機率趨近 0。用 `prior = "map"` 加上弱先驗，就會正常收斂。

一題的機率趨近 0 時，ML 在 logit 尺度上沒有有限的極大值，EM 只以 1/k 的速度接近上確界。有三種處理方式。

- `prior = "map"`（預設）：弱先驗讓解回到內部。
- `bounds = list(guess = c(-9.21, 9.21))`：有範圍的 ML（GDINA 把機率限制在 [1e-4, 1 − 1e-4]）。每 25 輪檢查一次漂移。漂移的元素直接跳到界上，目標函數沒有下降才接受。`fit$at_bounds` 列出停在界上的元素。這適合只有一個座標走向邊界的情況，例如 DINA 的猜測與失誤。G-DINA 的 logit 寫法有好幾個係數一起走（b0 → −∞、b1 → +∞），單一座標的界幫不上忙，請用 MAP。
- `newton = TRUE`（預設）：每 25 輪檢查一次漂移。在漂移元素的子空間對邊際目標取牛頓方向，沿著它把步長一路加倍，直到目標不再上升。幾個係數一起走向邊界時也適用。`fit$toward_boundary` 列出被推向邊界的元素。它們的估計值只表示「很大」，數字本身沒有意義。
- `newton = FALSE` 時只回報：`fit$drifting` 列出還在穩定移動的元素。

### 個人分數

`cond_scores(fit)` 每個人一列，給每個 `quadrature()` 變數的事後平均（EAP）與標準差。可以用 `cond_ecm()` 或 `cond_cavi()` 的擬合，也可以用 `cond_gibbs()` 的抽樣。`cond_reliability(fit)` 是這些平均的經驗信度，var(EAP) / (var(EAP) + mean(SD²))。

ECM 之後，只有一個一維潛在變數的模型還有三種方法：`"wle"`（Warm 的加權概似）、`"jeffreys"`（Jeffreys 先驗的 MAP，kits 套件稱為 WLE）、`"map"`（模型先驗的事後眾數）。前兩種差 Σ p l′ l″ / (2I)。這一項在 Rasch、PCM、GPCM、logit 2PL、NRM 與 logit GRM 是 0，在 probit 不是。

```r
head(cond_scores(fit_ecm), 3)
#> unit   theta     se
#>    1  -0.182  0.580
#>    2  -0.078  0.575
#>    3  -1.029  0.641
head(cond_scores(fit_ecm, "wle"), 3)
#> unit   theta     se
#>    1  -0.138  0.684
#>    2  -0.012  0.671
#>    3  -1.569  0.955
```

### 用抽樣比較模型

`cond_fit_indices(draws)` 給 DIC、WAIC 與 LOO。預設對每次抽樣，把標上 `quadrature()` 或 `enumerate()` 的潛在變數積分掉。這樣才能比較潛在變數不同的模型。`anova(draws1, draws2)` 把模型排成一張表，`loo::loo(draws)` 也能用。`type = "conditional"` 用抽到的個人值上的密度，只能比較潛在變數相同的模型。

## 步驟與回呼（仿 luz）

luz 把訓練迴圈固定下來。使用者換掉其中一步，或在固定的時間點掛回呼。jaba 用同樣的分工，方便教學，也方便自訂。

```r
s <- cond_setup(cm, "gibbs")        # 或 "ecm"；方法的設定也放這裡，例如 prior = "ml"
s                                   # 一次掃描的每一步：名稱、種類、它抽的條件分配
#> jaba setup: one Gibbs sweep, 7 steps
#>  1. a + b  [item]
#>       MH for the two parameters of an item at once, without the augmentation variables:
#>       proposal N(x + G^-1 g, G^-1) from the gradient g of the log conditional and the Fisher
#>       information G at x
#>  2. (augment)  [augment]
#>       augmentation variables given everything: omega ~ Polya-Gamma(size, eta) for logit rows,
#>       z ~ N(eta, 1) truncated by y for probit rows, 1 / v ~ InverseGaussian for asymmetric
#>       Laplace rows
#>  3. a  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  4. b  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  5. theta  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  6. (linked groups)  [link]
#>       one MH step that moves weakly linked groups together with the items they mostly
#>       answered (directions found in burn-in; does nothing in other models)
#>  7. (group moves)  [moves]
#>       shift or rescale a whole vector together with the change of the other parameters that
#>       keeps the likelihood the same; the size of the move is drawn from its exact conditional
#>       (moves = TRUE)
fit <- cond_fit(s, n_iter = 2000, n_burn = 1000)
```

沒有換步驟，也沒有回呼時，`cond_fit()` 和 `cond_gibbs()`、`cond_ecm()` 用同一個種子的結果完全相同，因為跑的是同一串步驟。

### 換掉一步

步驟是 `ctx` 的函數。它從 `ctx$values` 讀目前的值，再把新的值寫回去。`ctx$data` 是資料與常數。

```r
# 自己寫 2PL 難度的 Polya-Gamma 抽樣：eta = c0 + c1 * b，c1 = -a，c0 = a * theta
my_b <- function(ctx) {
  v <- ctx$values; person <- ctx$data$person; item <- ctx$data$item
  a <- v$a[item]
  omega <- cond_draw_pg(1, a * (v$theta[person] - v$b[item]))
  prec <- 1 / 1.5^2 + rowsum(omega * a^2, item)[, 1]
  num <- rowsum(omega * a^2 * v$theta[person] - a * (v$y - 0.5), item)[, 1]
  ctx$values$b <- rnorm(length(prec), num / prec, 1 / sqrt(prec))
}
s2 <- set_step(s, "b", my_b)
set.seed(2)
check <- cond_geweke(s2)            # 整次掃描還對不對？
max(abs(check$z))                   # 34 個動差的 z 值
#> [1] 1.805264
```

- Gibbs：你的步驟要讓這個區塊的全條件分配不變（精確抽樣或 MH）。它在抽擴充變數之前執行，看不到擴充變數，和內建的 MH 區塊一樣。步驟寫錯時，`cond_geweke()` 的 z 值會很大。
- `cond_log_conditional(ctx, "b", values)` 給每個元素的對數全條件密度（差一個常數），所以寫 MH 只要幾行。
- ECM：步驟用 `ctx$weights`（事後權重，單位 × 節點）和 `ctx$nodes` 算新的參數。請用 `cond_check_ecm()` 檢查。有自己的 CM 步時，不合併相同的人，格點也是固定的。
- `add_step()` 多加一步，內建的步驟都留著。
- 步驟改了資料、改了長度，或給出不是有限的值，會馬上停下來，並說是哪一步。

### 回呼

`cond_callback()` 在六個時間點呼叫：`on_fit_begin`、`on_iter_begin`、`on_step_begin`、`on_step_end`、`on_iter_end`、`on_fit_end`。

```r
# 看 EM 怎麼收斂：每一輪記下難度與目標函數
e <- cond_setup(cm, "ecm", accelerate = FALSE)
fit <- cond_fit(e, callbacks = cond_callback_history())
matplot(fit$records$b, type = "l")

# 自己寫的回呼：提早停
stop_early <- cond_callback(on_iter_end = function(ctx) if (ctx$iter >= 50) ctx$stop <- TRUE)
fit_50 <- cond_fit(e, callbacks = stop_early)
c(all = fit$iterations, stopped = fit_50$iterations)
#>     all stopped
#>     120      50
```

用 `ctx$log(name, value)` 存的值在 `fit$records`。內建的回呼有 `cond_callback_progress()`、`cond_callback_history()`、`cond_callback_loglik()`（每次掃描的對數概似）和 `cond_callback_person_fit()`（作答時間的個人適配）。`accelerate = TRUE` 時，SQUAREM 也會從外插的值跑幾輪，所以回呼看到的目標函數可能暫時下降。教學時請用 `accelerate = FALSE`。

### 可以自訂什麼

- 式子與連結函數：模型裡可以寫任何 R 式子，也可以用自己的函數（`options(jaba.ir.custom_funs = list(f = ...))`，或直接用呼叫環境裡的函數）。規劃器認不出來的形式，Gibbs 用 MH，ECM 用數值牛頓步。
- 更新方式：`set_step()`、`add_step()`、`order_steps()`、`add_move()`（幾個變數一起提議）。
- 觀察與控制擬合：`cond_callback()`。
- 新的分配：`cond_distribution()` 登記對數密度，每列一個數，引數都是純量。套件不知道它的形式，所以相關的參數在 Gibbs 用 MH，在 ECM 用數值牛頓步。其他形式的分配要改 jaba.ir（`dsl_dists`）與 jaba（`dist_table`）的表。

## 檢查

這些檢查只讀 IR，規劃得出來的模型都能跑。

| 函數 | 檢查什麼 |
|---|---|
| `cond_check_conditionals()` | 常態、多變量常態、Gamma、逆 Gamma、beta、Dirichlet、Wishart 與逆 Wishart 區塊：log q(x) 減掉從宣告直接算的（擴充）全條件，在亂數點上是不是常數 |
| `cond_geweke()` | 前向模擬（從 IR 產生）和逐次條件鏈的動差是否一致 |
| `cond_sbc()` | 模擬校準：真值在抽樣裡的名次是不是均勻。任何會給抽樣的擬合都能用 |
| `cond_check_ecm()` | 目標函數單調、梯度接近 0、`optim()` 從解出發爬不上去。從隨機的起始值再跑。也看界上的導數、節點的距離、更細的格點、用到的列數，以及合併相同的人有沒有影響 |

```r
cond_check_conditionals(cm, plan) < 1e-10   # 每個區塊的差的範圍（這裡大約 1e-13）
#>     a     b theta a + b
#>  TRUE  TRUE  TRUE  TRUE
cond_check_ecm(fit_ecm, seed = 1)
#> Checks of a cond_ecm() fit (converged = TRUE)
#> check               worst      limit  passed  detail
#> monotone         8.75e-12  -0.000905  TRUE
#> gradient         1.81e-05      0.141  TRUE    largest at a[1]
#> optim_gain       2.27e-13   0.000905  TRUE
#> optim_diff       2.48e-09                     no limit
#> starts           7.84e-12      0.001  TRUE    3 of 3 starts end at the same height
#> bound_gradient          0      0.141  TRUE
#> node_spacing        0.797        1.5  TRUE    posterior sds
#> grid_change      1.73e-07        0.1  TRUE
#> rows_wrong              0          0  TRUE
#> collapse_diff   -7.96e-13   0.000905  TRUE
#> unbounded               0          0  TRUE
#> All checks passed
```

## 速度

- `cond_graph(cm)` 印出模型的宣告圖：每條宣告讀哪些變數（父），哪些宣告讀它（子）。確定性的宣告代入式子之後仍留在圖上，標成 `determ (inlined)`。
- ECM 的 E 步與常態區塊的 CM 步，一次算完所有節點。積分變數多一維給節點，`v[a, b]` 改寫成 `v[a, b, .q]`。結果和逐節點的迴圈相同（測試比到 1e-12）。不支援的式子會改用迴圈。
- 逐列的化簡（`prod(alpha[person, ]^Q[item, ])`）會快取，以讀到的變數值為鍵。輸入相同才重用，所以不會給錯的值。
- 形狀固定的算術用 C++（`src/nodes.cpp`）：logit 子宣告對常態區塊的 Pólya–Gamma 期望貢獻（事後權重小於 1e-14 的節點跳過），以及 logit 概似。式子本身仍由 R 求值。
- 預測式在積分變數上是線性時，常態、logit 與 `ordered_logistic()` 的列有自己的核心（`src/local.cpp`）。常態的列只需要這個人的節點的動差。logit 的列在預測式只動了不到 0.02 時，用上一次完整計算的展開式。放節點與標準誤的分數都用精確的導數。測試拿它們和一般的路徑比較。
- 抽樣器與分配的核心在只有標頭的 libjaba（`LinkingTo: libjaba`）。

下表是秒數，在 Apple M4（R 4.5.3、2 條執行緒）上跑兩次取較快的一次。當時電腦還在做別的事。資料是模擬的。RT 是 `rt_model("cross")`，作答與時間，有能力與速度。

| 模型 | 人數 | 題數 | `cond_ecm(prior = "ml")` | `cond_se()` |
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

rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sigma ~ gamma(2, 1)
  theta ~ normal(0, sigma, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
fit_rasch <- cond_ecm(cond_model(rasch, rasch_data), prior = "ml", tol = 1e-10)
sprintf("%.4f", logLik(fit_rasch))
#> [1] "-1381.3505"
# glmer 在這裡警告它的梯度檢查沒通過（max|grad| = 0.015）
fit_glmer <- suppressWarnings(lme4::glmer(y ~ 0 + item + (1 | person), family = binomial, nAGQ = 21,
  data = data.frame(y = rasch_data$y, item = factor(item), person = factor(person))))
sprintf("%.4f", logLik(fit_glmer))
#> [1] "-1381.3507"
c(jaba = fit_rasch$values$sigma, glmer = sqrt(lme4::VarCorr(fit_glmer)$person[1]))   # theta 的標準差
#>     jaba    glmer
#> 1.247686 1.247844
```

抽樣器用 `cond_geweke()` 和先驗比對。要跑這些測試，請設 `JABA_COND_LONG=true`。

## 測試

測試在 `tests/testthat/`。有些測試和其他套件比較（mirt、TAM、lavaan、lme4、GDINA 等），沒有裝那個套件時會略過。`JABA_COND_LONG=true` 加上比較久的測試。

## 目前的限制

- 一個變數只能由一個宣告定義。重複定義時 `cond_model()` 會停下來（`jaba_model: defined more than once`）。
- 混合模型的 ECM 要自己給不對稱的起始值，例如兩類的 `p` 一高一低。對稱的起始值會停在兩類完全相同的點（兩類的 LCA、150 人、6 題：兩類的 `p` 平均都是 0.44）。這時 `cond_ecm()` 會給警告與 `converged = FALSE`，但不會自己換起始值。只有幾類相同時，警告會說是哪幾類。Gibbs 有標籤交換的問題，目前沒有處理。
- `cond_gibbs(chains = )` 的鏈一條接一條跑，沒有平行。亂數起始點在模型起始值的附近，不保證每個眾數都有鏈。
- 不可識別的模型不會在擬合時被擋下。`cond_se()` 把不可識別的元素標成 `NA`，要自己看。
- 預設是乘積格點，節點數是每維點數的 D 次方，維度高時很大。`n_nodes = "stroud7"` 給 3 到 6 維的 `multi_normal()` 變數較小的格點，沒有適應時偏粗，所以不是預設。bifactor 模型會自動降低維度。
- 不積分時，ECM 找的是聯合事後眾數，CFA 的 Phi 會縮向 0（N = 100 時對角大約是 0.03）。這是階層模型的聯合眾數本來就有的退化，不是邊際 ML。要估 Phi，就把因素標上 `quadrature()`。
- 適應式求積在階段之間換格點，目標函數就換成另一個數值近似，所以只有每個階段之內保證單調。`enumerate()` 的變數要是類別或 Bernoulli。類別變數沒有加總掉時，ECM 會停下來。
- 成長曲線與 SEM 用集中的參數化。先驗很模糊（例如 `mu ~ normal(0, 10)`）而人數很少時，平均和潛在變數一起移動，混合很慢。
- ML 的估計值不存在時（例如參數跑向邊界），SQUAREM 幫不上忙。外插大多被拒絕，每輪多花一步 ECM。

## 來源

抽樣器（Pólya–Gamma、截斷常態、反高斯等）在 libjaba 的 `rng.hpp`。Pólya–Gamma 抽樣器譯自 Julia 套件 PolyaGammaSamplers.jl（MIT），那個套件又跟著 BayesLogit。純 C++ 的 `pnorm` 與 `qnorm` 移植自 R 的 nmath。聲明在 libjaba 的 `inst/COPYRIGHTS`。

## 引用

還沒有論文。`citation("jaba")` 給這個套件的引用格式：

```r
citation("jaba")
#> To cite the jaba package in publications use:
#>
#>   Tsai J (2026). _jaba: Conditional Updates (Gibbs and ECM) Planned
#>   from the jaba.ir Graph_. R package version 0.11.0.
#>
#> A BibTeX entry for LaTeX users is
#>
#>   @Manual{,
#>     title = {{jaba}: Conditional Updates (Gibbs and ECM) Planned from the jaba.ir Graph},
#>     author = {Jie-Wen Tsai},
#>     year = {2026},
#>     note = {R package version 0.11.0},
#>   }
```

## 授權

jaba 是自由軟體，以 GNU General Public License 第 3 版或之後的版本（GPL (>= 3)）釋出，全文見 [LICENSE.md](LICENSE.md)。Copyright (C) 2026 Jie-Wen Tsai。

jaba 連結 libjaba（GPL (>= 3)）。libjaba 有改寫自 R 的 nmath、PolyaGammaSamplers.jl 與 BayesLogit 的部分，聲明在 libjaba 的 `inst/COPYRIGHTS`。jaba 也呼叫 Rcpp、RcppArmadillo 與 RcppParallel，但不包含它們。
