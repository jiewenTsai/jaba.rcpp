# 仿射積分變數的快速路徑 -------------------------------------------------------------
#
# ECM 的 E 步與 CM 步要在每個積分節點算子宣告的概似。R/nodes.R 的作法是把式子在
# 「列 × 節點」上整個求值，N = 1000、J = 20、21 個節點時每個式子要配置 42 萬個元素，
# 每次迭代配置上百 MB。大部分模型的線性預測式對積分變數是仿射的：
#   eta(r, q) = g0[r] + sum_d G[r, d] * t(u_r, q, d)
# 所以只要以列為單位求值 1 + D 次得到 g0、G，其餘（展開到節點、算概似、乘節點權重）
# 在 C++ 的融合迴圈裡做（src/nodes.cpp 的 .affine_loglik、.affine_normal_part），
# 對數密度來自 libjaba/dist.hpp。
#
# 仿射與否只看式子的結構（affine_in()），
# 不符合（例如 DINA 的乘積、LCA 的 mu[z]）就回傳 NULL，呼叫端退回原本的路徑。

affine_available <- function(setup) {
  # 聯合積分只收全是連續變數的（bifactor、SEM 的 eta1、eta2）；列舉的離散變數走原本的路徑
  !is.null(setup$latent) && !isTRUE(setup$discrete) && !is.null(setup$stack_cache) &&
    (!isTRUE(setup$joint) || length(setup$disc_cols) == 0)
}

affine_n_units <- function(setup, values) setup$n_units %||% length(values[[setup$latent]])

# 積分變數設成每個單位一個值（Tm 是單位 × 維度）
set_latent_units <- function(setup, values, Tm) {
  if (isTRUE(setup$joint)) return(set_joint(setup, values, Tm))
  v <- setup$latent
  if (!is.null(setup$scatter)) {
    values[[v]][setup$scatter$elem] <- Tm[setup$scatter$unit, 1]
  } else if (is.null(setup$unit_elems)) {
    values[[v]][] <- Tm[, 1]
  } else {
    for (d in seq_len(ncol(Tm))) values[[v]][setup$unit_elems[, d]] <- Tm[, d]
  }
  values
}

# 節點值（單位 × 節點 × 維度），每個 ECM 階段算一次。所有單位共用同一組格點時（不做適應、bifactor）
# 只傳 1 × Q × D，C++ 核心把它當共用格點讀：不複製 N 份，格點留在快取裡
affine_nodes <- function(setup, values) {
  cache <- setup$stack_cache
  if (is.null(cache$T)) {
    cache$T <- if (is.null(setup$node_array) || isTRUE(setup$shared_grid)) {
      dbl(array(setup$nodes, c(1L, dim(setup$nodes))))
    } else {
      dbl(node_values(setup, affine_n_units(setup, values)))
    }
  }
  cache$T
}

# 不動到使用者的亂數狀態
keep_seed <- function(expr) {
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = env)
  on.exit(if (had) assign(".Random.seed", old, envir = env) else if (exists(".Random.seed", envir = env)) rm(".Random.seed", envir = env))
  expr
}

# 式子對積分變數的仿射係數：list(g0 = 長度 n_rows，G = n_rows × D)。求值失敗回傳 NULL
# dims：只算這幾維（NULL 是式子讀到的每一維）
latent_affine_coef <- function(cm, setup, k, expr, values, dims = NULL) {
  n_rows <- cm$ir$decls[[k]]$n_rows
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  f <- function(Tm) eta_rows(cm, setup, k, expr, set_latent_units(setup, values, Tm))
  tryCatch({
    z <- matrix(0, n, D)
    g0 <- f(z)
    G <- matrix(0, n_rows, D)
    for (d in dims %||% read_by(cm, setup, k, expr, D)) {
      e <- z
      e[, d] <- 1
      G[, d] <- f(e) - g0
    }
    list(g0 = dbl(g0), G = G)
  }, error = function(e) NULL)
}

# 式子讀到積分變數的哪幾維（反應是積分變數時也算）。其他維度的係數是 0
read_by <- function(cm, setup, k, expr, D) {
  if (!isTRUE(setup$joint)) return(seq_len(D))
  vars <- c(all.vars(expr), cm$ir$decls[[k]]$target)
  as.integer(unlist(lapply(setup$parts, \(p) if (p$var %in% vars) p$cols)))
}

# 預測式在每一列的值。反應是積分變數時減掉反應
eta_rows <- function(cm, setup, k, expr, values) {
  out <- eval_decl(cm, k, expr, values)
  if (cm$ir$decls[[k]]$target %in% setup$latent) out <- out - decl_target(cm, k, values)
  rep_len(out, cm$ir$decls[[k]]$n_rows)
}

# 式子的形狀（是不是仿射、斜率讀哪些參數）只看模型：成立時存在 setup$shape_cache，換了格點或階段都沿用。
# 不成立可能只是參數值剛好不是有限的數，只記在這個階段的 stack_cache
shape_memo <- function(setup, key, compute) {
  hit <- setup$stack_cache[[key]]
  if (!is.null(hit)) return(hit)
  val <- setup$shape_cache[[key]] %||% compute()
  if (!isFALSE(val) && !is.null(setup$shape_cache)) assign(key, val, envir = setup$shape_cache)
  assign(key, val, envir = setup$stack_cache)
  val
}


# 一個子宣告的分配資訊：kind（同 .affine_loglik）、線性預測式，以及不讀積分變数的其他參數
affine_family <- function(cm, setup, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$truncated) return(NULL)
  lat <- setup$latent
  # 反應本身是積分變數（zeta ~ normal(cc * theta, s)）：常態時把它移到右邊，預測式是平均減反應，資料是 0
  own <- d$target %in% lat
  if (own && !(cm$families[[k]]$type == "gauss" && !cm$families[[k]]$log_response && length(setup$disc_cols) == 0)) return(NULL)
  free_of_latent <- function(...) !any(unlist(lapply(list(...), all.vars)) %in% lat)
  y <- if (own) numeric(d$n_rows) else decl_target(cm, k, values)
  none <- numeric(0)
  one <- matrix(0, 0, 0)
  if (is_ordinal_dist(d$dist)) {
    a <- jaba.graph::ir_dist_args(d)
    if (!free_of_latent(a$cut, a$disc)) return(NULL)
    cut <- eval_decl_mat(cm, k, a$cut, values)
    disc <- if (is.null(a$disc)) matrix(1, 1, 1) else eval_decl_mat(cm, k, a$disc, values)
    return(list(kind = 3L, eta = a$eta, y = dbl(y), a1 = none, a2 = none, otype = ordinal_type(d$dist),
      cut = dbl(cut), disc = dbl(disc)))
  }
  fam <- cm$families[[k]]
  if (fam$type == "logit") {
    if (!free_of_latent(fam$size)) return(NULL)
    return(list(kind = 0L, eta = fam$eta, y = dbl(y), a1 = dbl(rep_len(eval_decl(cm, k, fam$size, values), d$n_rows)),
      a2 = none, otype = 0L, cut = one, disc = one))
  }
  if (fam$type == "probit") {
    return(list(kind = 1L, eta = fam$eta, y = dbl(y), a1 = none, a2 = none, otype = 0L, cut = one, disc = one))
  }
  if (fam$type == "gauss") {
    if (!free_of_latent(fam$scale)) return(NULL)
    sd <- rep_len(eval_decl(cm, k, fam$scale, values), d$n_rows)
    resp <- if (fam$log_response) log(y) else y
    jac <- if (fam$log_response) -resp else none
    return(list(kind = 2L, eta = fam$eta, y = dbl(resp), a1 = dbl(sd), a2 = dbl(jac), otype = 0L, cut = one, disc = one))
  }
  NULL
}

# NRM：z = Z0 + Z1 t（一維積分變數），回傳 kind 4 的分配資訊。
# 線性檢查與「Z0、Z1 各依賴哪些參數」每個 ECM 階段只做一次（cat_affine_deps()）；
# 之後 Z0、Z1 各自依讀到的參數快取：更新斜率時 Z0 不重算，更新截距時 Z1 不重算
affine_cat_family <- function(cm, setup, k, values, unit) {
  d <- cm$ir$decls[[k]]
  if (d$dist != "dcatlogit" || d$truncated || ncol(setup$nodes) != 1 || anyNA(unit)) return(NULL)
  z <- jaba.graph::ir_dist_args(d)$z
  n_units <- affine_n_units(setup, values)
  at <- function(v, t) eval_decl_mat(cm, k, z, set_latent_units(setup, v, matrix(t, n_units, 1)))
  cache <- setup$stack_cache
  key <- paste0("catdep:", k)
  dep <- if (is.null(cache)) NULL else cache[[key]]
  if (is.null(dep)) {
    dep <- cat_affine_deps(cm, setup, z, values)
    if (!is.null(cache)) cache[[key]] <- dep
  }
  if (isFALSE(dep)) return(NULL)
  Z0 <- memo_by_vars(setup, paste0("catZ0:", k), dep$z0, values, \() at(values, 0))
  Z1 <- memo_by_vars(setup, paste0("catZ1:", k), dep$z1, values, \() at(values, 1) - Z0)
  none <- numeric(0)
  list(kind = 4L, y = dbl(decl_target(cm, k, values)), a1 = none, a2 = none, otype = 0L,
    cut = dbl(Z0), disc = dbl(Z1), g0 = numeric(d$n_rows), G = matrix(0, d$n_rows, 1))
}

# z 對積分變數是不是仿射（不是時是 FALSE），以及 Z0、Z1 各依賴哪些變數。只看式子，斜率的起始值全是 0 也不漏
cat_affine_deps <- function(cm, setup, z, values) {
  if (!affine_in(z, setup$latent)) return(FALSE)
  vars <- expr_vars(z, values, setup)
  list(z0 = intersect(vars, offset_reads(z, setup$latent)), z1 = intersect(vars, slope_reads(z, setup$latent)))
}

# 子宣告 k 的對數概似。W 是 NULL 時回傳單位 × 節點的加總，否則回傳每列 sum_q W ll（長度 n_rows）。
# unit 是每列讀的單位（1 起算）。不適用時回傳 NULL
affine_loglik <- function(cm, setup, k, values, unit, W = NULL) {
  unit <- as.integer(unit)
  fa <- affine_parts(cm, setup, k, values, unit)
  if (is.null(fa)) return(NULL)
  fast <- if (is.null(W)) fast_unit_loglik(cm, setup, k, values, unit, fa) else fast_row_loglik(cm, setup, k, values, unit, fa, W)
  if (!is.null(fast)) return(fast)
  out <- affine_direct(cm, setup, k, values, unit, fa, W)
  if (is.null(W)) out else as.vector(out)
}

# 逐列逐節點算。rows 只算這幾列
affine_direct <- function(cm, setup, k, values, unit, fa, W = NULL, rows = NULL) {
  freq <- row_freq(setup, k) %||% numeric(0)
  if (!is.null(rows)) {
    n <- length(unit)
    pick <- \(x) if (is.matrix(x) && nrow(x) == n) x[rows, , drop = FALSE] else if (!is.matrix(x) && length(x) == n && n > 1) x[rows] else x
    fa[c("y", "g0", "G", "a1", "a2", "cut", "disc")] <- lapply(fa[c("y", "g0", "G", "a1", "a2", "cut", "disc")], pick)
    freq <- pick(freq)
    unit <- unit[rows]
  }
  .affine_loglik(fa$kind, fa$y, fa$g0, fa$G, unit, affine_nodes(setup, values), fa$a1, fa$a2, fa$otype,
    fa$cut, fa$disc, if (is.null(W)) matrix(0, 0, 0) else dbl(W), as.integer(affine_n_units(setup, values)), freq)
}

# 分配的資訊與線性預測式的係數。不適用時回傳 NULL
affine_parts <- function(cm, setup, k, values, unit) {
  if (!affine_available(setup)) return(NULL)
  # 依賴剪枝：分配的其他參數（切點、斜率）與線性預測式的係數各自依「式子讀到的變數」快取。
  # 牛頓步只改切點時，g0、G 不重算（反之亦然）
  d <- cm$ir$decls[[k]]
  fa <- memo_by_vars(setup, paste0("fam:", k), family_vars(cm, k, setup), values, \() {
    f <- affine_family(cm, setup, k, values)
    if (is.null(f)) f <- affine_cat_family(cm, setup, k, values, unit)
    f %||% FALSE
  })
  if (isFALSE(fa)) return(NULL)
  if (is.null(fa$g0)) {
    if (!affine_in(fa$eta, setup$latent)) return(NULL)
    vars <- expr_vars(fa$eta, values, setup)
    # 積分變數的係數 G 通常只讀一部分的參數（截距變了不用重算）
    dep <- shape_memo(setup, paste0("load:", k, ":", deparse1(fa$eta)), \() intersect(vars, slope_reads(fa$eta, setup$latent)))
    coef <- \(dims) latent_affine_coef(cm, setup, k, fa$eta, values, dims) %||% FALSE
    zero <- memo_by_vars(setup, paste0("zero:", k), vars, values, \() coef(integer()))
    load <- if (isFALSE(zero)) FALSE else memo_by_vars(setup, paste0("load:", k), dep, values, \() coef(NULL))
    if (isFALSE(load)) return(NULL)
    fa$g0 <- zero$g0
    fa$G <- load$G
  }
  fa
}

# 類別概似在節點權重下的期望值，加上 moved 各方向的梯度與負 Hessian，依 group 加總（.affine_score）。
# moved 是空的時候只有期望值。moved 不經過快取：移動過的值只用一次，存進去會把目前的值擠掉
affine_score <- function(cm, setup, k, values, moved, h, unit, W, group, n, hess) {
  if (!has_score(cm, k)) return(NULL)
  unit <- as.integer(unit)
  base <- affine_parts(cm, setup, k, values, unit)
  if (is.null(base)) return(NULL)
  d <- cm$ir$decls[[k]]
  cat <- d$dist == "dcatlogit"
  a <- jaba.graph::ir_dist_args(d)
  ok <- TRUE
  bumped <- lapply(moved, \(v) {
    changed <- names(v)[!mapply(identical, v, values[names(v)])]
    out <- base[c("g0", "G", "cut", "disc")]
    if (cat) {
      n_units <- affine_n_units(setup, v)
      z <- \(t) eval_decl_mat(cm, k, a$z, set_latent_units(setup, v, matrix(t, n_units, 1)))
      z0 <- z(0)
      return(utils::modifyList(out, list(cut = dbl(z0), disc = dbl(z(1) - z0))))
    }
    if (any(all.vars(a$cut) %in% changed)) out$cut <- dbl(eval_decl_mat(cm, k, a$cut, v))
    if (any(all.vars(a$disc) %in% changed)) out$disc <- dbl(eval_decl_mat(cm, k, a$disc, v))
    if (any(all.vars(a$eta) %in% changed)) {
      co <- latent_affine_coef(cm, setup, k, a$eta, v)
      if (is.null(co)) {
        ok <<- FALSE
        return(out)
      }
      out$g0 <- dbl(co$g0)
      out$G <- dbl(co$G)
    }
    out
  })
  if (!ok) return(NULL)
  fast <- if (score_kind(d$dist) == 5L) cum_logit_score(cm, setup, k, values, base, bumped, h, unit, W, group, n, hess)
  if (!is.null(fast)) return(fast)
  .affine_score(score_kind(d$dist), base$y, base[c("g0", "G", "cut", "disc")], bumped, h, unit, affine_nodes(setup, values), dbl(W),
    hess, as.integer(group), as.integer(n), row_freq(setup, k) %||% numeric(0))
}

# 常態區塊一個子宣告的期望貢獻（同 child_normal_part_nodes()，但不展開節點）。
# 線性預測式對區塊變數 x 與積分變數雙線性：eta = A + B x + sum_d (C_d + D_d x) t_d
child_normal_part_affine <- function(cm, setup, b, child, values, weights) {
  if (!affine_available(setup) || isTRUE(child$dynamic) || b$var %in% setup$latent) return(NULL)
  k <- child$decl
  fam <- cm$families[[k]]
  own <- cm$ir$decls[[k]]$target %in% setup$latent
  if (!fam$type %in% c("logit", "probit", "gauss") || cm$ir$decls[[k]]$truncated || (own && (fam$type != "gauss" || fam$log_response))) {
    return(NULL)
  }
  unit <- as.integer(latent_elem(setup, k))
  rows <- !is.na(child$elem)
  if (anyNA(unit[rows])) return(NULL)
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  n_rows <- cm$ir$decls[[k]]$n_rows
  f <- function(vals, x, Tm) {
    vals[[b$var]][] <- x
    eta_rows(cm, setup, k, fam$eta, set_latent_units(setup, vals, Tm))
  }
  # 對區塊變數的斜率：B + sum_d D_d t_d
  slopes <- function(vals, t1 = affine_step(b, values)) {
    z <- matrix(0, n, D)
    B <- f(vals, t1, z) - f(vals, 0, z)
    Dm <- matrix(0, n_rows, D)
    for (d in read_by(cm, setup, k, fam$eta, D)) {
      e <- z
      e[, d] <- 1
      Dm[, d] <- f(vals, t1, e) - f(vals, 0, e) - B
    }
    list(B = B / t1, D = Dm / t1)
  }
  # 斜率讀到哪些參數（FALSE：不是雙線性）。大部分區塊的斜率不變，或只跟著一個參數走，不必每次重算
  dep <- shape_memo(setup, paste0("bil:", k, ":", b$var), \() {
    if (!affine_in(fam$eta, b$var) || !affine_in(fam$eta, setup$latent)) return(FALSE)
    intersect(expr_vars(fam$eta, values, setup), slope_reads(fam$eta, b$var))
  })
  if (isFALSE(dep)) return(NULL)
  fa <- affine_parts(cm, setup, k, values, unit)
  s <- if (!is.null(fa)) tryCatch(memo_by_vars(setup, paste0("slope:", k, ":", b$var), dep, values, \() slopes(values)), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  sel <- which(rows)
  x <- values[[b$var]][child$elem[sel]]
  # eta = g0 + G t = (A + C t) + (B + D t) x
  p <- fast_normal_part(cm, setup, k, values, fa, s, x, sel, unit, weights)
  if (is.null(p)) p <- .affine_normal_part(fa$kind, dbl(fa$g0[sel] - s$B[sel] * x), dbl(s$B[sel]), dbl(fa$G[sel, , drop = FALSE] - s$D[sel, , drop = FALSE] * x),
    dbl(s$D[sel, , drop = FALSE]), dbl(x), unit[sel], affine_nodes(setup, values), dbl(weights),
    dbl(fa$y[sel]), dbl(if (length(fa$a1) == 0) 0 else fa$a1[sel]))
  e <- child$elem[sel]
  f <- row_freq(setup, k)[sel] %||% 1
  list(prec = sum_by(as.vector(p$prec) * f, e, b$n_elem), num = sum_by(as.vector(p$num) * f, e, b$n_elem))
}

# ---- 依賴剪枝的快取 ----------------------------------------------------------------------
# 式子讀到的變數（不含積分變數：仿射係數在積分變數設成 0、1 時求得，和它目前的值無關）
expr_vars <- function(expr, values, setup) setdiff(intersect(all.vars(expr), names(values)), setup$latent)

decl_vars <- function(cm, k, setup) {
  d <- cm$ir$decls[[k]]
  vars <- c(d$target, unlist(lapply(jaba.graph::ir_dist_args(d), all.vars)))
  setdiff(intersect(vars, names(cm$values)), setup$latent)
}

# affine_family() 讀到的變數：反應、size、標準差、切點、斜率，不含預測式
family_vars <- function(cm, k, setup) {
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  a <- jaba.graph::ir_dist_args(d)
  read <- if (is_ordinal_dist(d$dist)) a[c("cut", "disc")] else
    switch(fam$type %||% "", logit = fam["size"], probit = list(), gauss = fam["scale"])
  if (is.null(read)) return(decl_vars(cm, k, setup))
  setdiff(intersect(c(d$target, unlist(lapply(read, all.vars))), names(cm$values)), setup$latent)
}

# 這些變數的值和上次一樣就回傳上次的結果（存在這個 ECM 階段的 stack_cache）
memo_by_vars <- function(setup, key, vars, values, compute) {
  cache <- setup$stack_cache
  snap <- values[vars]
  hit <- cache[[key]]
  if (!is.null(hit) && identical(hit$snap, snap)) return(hit$val)
  val <- compute()
  cache[[key]] <- list(snap = snap, val = val)
  val
}
