# 擬合結果的圖：估計值與區間、軌跡、一組擬合。用 base graphics。

# 照名稱挑元素：變數名稱（全部元素）、元素名稱，或變數裡沒有的就停下來
pick_elements <- function(names, pars) {
  if (is.null(pars)) return(seq_along(names))
  block <- sub("\\[.*$", "", names)
  lost <- pars[!pars %in% c(block, names)]
  if (length(lost) > 0) {
    stop(sprintf("jaba: the fit has no `%s`.%s It has %s", lost[1], did_you_mean(lost[1], unique(c(block, names))),
      paste(utils::head(unique(block), 12), collapse = ", ")), call. = FALSE)
  }
  which(block %in% pars | names %in% pars)
}

# 幾格圖排成幾列幾欄，畫完還原
with_panels <- function(n, draw) {
  cols <- min(3, ceiling(sqrt(n)))
  old <- graphics::par(mfrow = c(ceiling(n / cols), cols), mar = c(4, 4, 2, 1), mgp = c(2.2, 0.7, 0), las = 1)
  on.exit(graphics::par(old))
  draw()
}

plot_ink <- c(line = "#2B6CB0", band = "#90CDF4", grey = "#A0AEC0", second = "#C05621", third = "#2F855A", fourth = "#6B46C1")

# 一個變數一格：點與區間。tab 有 par、estimate、lower、upper
plot_intervals <- function(tab, note) {
  block <- sub("\\[.*$", "", tab$par)
  # 沒有索引的參數放在同一格
  single <- !grepl("\\[", tab$par)
  panel <- ifelse(single, "parameters", block)
  groups <- unique(panel)
  if (length(groups) > 12) {
    stop(sprintf("jaba: %d panels do not fit on one page; choose variables with pars = c(%s)", length(groups),
      paste0("\"", utils::head(groups, 3), "\"", collapse = ", ")), call. = FALSE)
  }
  with_panels(length(groups), \() for (g in groups) {
    t <- tab[panel == g, ]
    n <- nrow(t)
    at <- rev(seq_len(n))
    label <- if (g == "parameters") t$par else sub("^[^[]*\\[(.*)\\]$", "\\1", t$par)
    range <- range(t$estimate, t$lower, t$upper, finite = TRUE)
    graphics::par(mar = c(3.4, min(9, 1.5 + 0.55 * max(nchar(label))), 2, 1))
    graphics::plot(t$estimate, at, xlim = range, ylim = c(0.5, n + 0.5), yaxt = "n", ylab = "", xlab = note, main = g, type = "n", bty = "n")
    graphics::grid(ny = NA, col = "#E2E8F0", lty = 1)
    if (range[1] < 0 && range[2] > 0) graphics::abline(v = 0, col = plot_ink[["grey"]], lty = 2)
    graphics::segments(t$lower, at, t$upper, at, col = plot_ink[["band"]], lwd = 3, lend = 1)
    graphics::points(t$estimate, at, pch = 19, col = plot_ink[["line"]], cex = 0.9)
    every <- if (n > 40) pretty(seq_len(n), 10) else seq_len(n)
    every <- every[every >= 1 & every <= n]
    graphics::axis(2, at = at[every], labels = label[every], tick = FALSE, cex.axis = 0.8)
  })
}

#' Plot a fit
#'
#' `type = "coef"` draws the estimates with their intervals, one panel per
#' variable. `type = "trace"` shows how the fit got there: the objective at every
#' iteration of [cond_ecm()], or the draws of [cond_gibbs()] with one colour per
#' chain.
#'
#' The intervals are those of `confint()` for an ECM fit and the quantiles of the
#' draws for Gibbs. For a plot of your own, use the numbers in `summary(fit)`.
#'
#' @param x A fit from [cond_ecm()], draws from [cond_gibbs()], or a set from
#'   [cond_fit_set()].
#' @param type `"coef"` or `"trace"`.
#' @param pars Names of variables (`"b"`) or of elements (`"b[item01]"`). The
#'   default is every parameter, without the persons, at most 9 elements for a trace.
#' @param level Level of the intervals.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' m <- rt_model("irt")
#' d <- cond_simulate(m, rt_design(N = 200, J = 4), at = list(a = 1, b = c(-1, 0, 0, 1)))
#' cm <- cond_model(m, d)
#' fit <- cond_ecm(cm)
#' plot(fit)
#' plot(fit, "trace")
#' draws <- cond_gibbs(cm, n_iter = 300, n_burn = 100, monitor = c("a", "b"))
#' plot(draws, "trace", pars = "b")
#' @name jaba-plot
NULL

#' @rdname jaba-plot
#' @export
plot.jaba_cond_ecm <- function(x, type = c("coef", "trace"), pars = NULL, level = 0.95, ...) {
  type <- match.arg(type)
  if (type == "trace") {
    if (!is.null(pars)) stop("jaba: the trace of cond_ecm() is the objective; `pars` is for type = \"coef\"", call. = FALSE)
    y <- x$objective
    graphics::plot(seq_along(y) - 1, y, type = "b", pch = 19, cex = 0.6, col = plot_ink[["line"]], bty = "n", las = 1, xlab = "iteration",
      ylab = if (identical(x$prior, "map")) "log posterior" else "log-likelihood",
      main = if (isTRUE(x$converged)) "converged" else "not converged")
    return(invisible(x))
  }
  est <- stats::coef(x)
  i <- pick_elements(names(est), pars)
  ci <- stats::confint(x, level = level)
  plot_intervals(data.frame(par = names(est)[i], estimate = unname(est[i]), lower = unname(ci[i, 1]), upper = unname(ci[i, 2])),
    sprintf("estimate, %g%% interval", 100 * level))
  invisible(x)
}

#' @rdname jaba-plot
#' @export
plot.jaba_cond_gibbs <- function(x, type = c("coef", "trace"), pars = NULL, level = 0.95, ...) {
  type <- match.arg(type)
  D <- x$draws
  if (is.null(pars)) {
    # 不畫每個人的潛在變數
    person <- unlist(x$cm$latent)
    pars <- setdiff(unique(sub("\\[.*$", "", colnames(D))), person)
    if (length(pars) == 0) pars <- NULL
  }
  i <- pick_elements(colnames(D), pars)
  if (type == "coef") {
    q <- apply(D[, i, drop = FALSE], 2, stats::quantile, probs = 0.5 + c(-1, 1) * level / 2, names = FALSE)
    plot_intervals(data.frame(par = colnames(D)[i], estimate = unname(colMeans(D[, i, drop = FALSE])), lower = q[1, ], upper = q[2, ]),
      sprintf("posterior mean, %g%% interval", 100 * level))
    return(invisible(x))
  }
  if (length(i) > 9) {
    message(sprintf("jaba: the first 9 of %d elements; choose others with pars =", length(i)))
    i <- i[1:9]
  }
  chain <- x$chain %||% rep(1L, nrow(D))
  # 有存預燒期時接在前面，編號到 0 為止
  burn <- 0L
  if (!is.null(x$burn)) {
    chain <- c(x$burn_chain %||% rep(1L, nrow(x$burn)), chain)
    D <- rbind(x$burn, D)
    burn <- max(table(chain[seq_len(nrow(x$burn))]))
  }
  ink <- unname(plot_ink[c("line", "second", "third", "fourth")])
  with_panels(length(i), \() for (j in i) {
    k <- stats::ave(seq_along(chain), chain, FUN = seq_along) - burn
    graphics::plot(range(k), range(D[, j]), type = "n", bty = "n", xlab = "draw", ylab = "", main = colnames(D)[j])
    if (burn > 0) graphics::rect(min(k), graphics::par("usr")[3], 0.5, graphics::par("usr")[4], col = "#EDF2F7", border = NA)
    for (h in unique(chain)) graphics::lines(k[chain == h], D[chain == h, j], col = ink[(match(h, unique(chain)) - 1) %% 4 + 1], lwd = 0.7)
  })
  invisible(x)
}

#' @rdname jaba-plot
#' @export
plot.jaba_cond_set <- function(x, pars = NULL, ...) {
  if (nrow(x$grid) < 2) stop("jaba: a plot of a set needs at least two fits", call. = FALSE)
  if (ncol(x$grid) > 1) stop("jaba: plot() shows a set over one name; use summary(x) for a grid", call. = FALSE)
  M <- stats::coef(x)
  M <- M[pick_elements(rownames(M), pars), , drop = FALSE]
  block <- ifelse(grepl("\\[", rownames(M)), sub("\\[.*$", "", rownames(M)), "parameters")
  groups <- unique(block)
  at <- x$grid[[1]]
  text <- !is.numeric(at)
  if (text) at <- seq_along(at)
  with_panels(length(groups), \() for (g in groups) {
    m <- M[block == g, , drop = FALSE]
    label <- if (g == "parameters") rownames(m) else sub("^[^[]*\\[(.*)\\]$", "\\1", rownames(m))
    ink <- grDevices::hcl.colors(nrow(m), "Dark 3")
    # 右邊留位置寫每條線的名稱
    graphics::plot(range(at) + c(0, 0.25 * diff(range(at))), range(m, finite = TRUE), type = "n", bty = "n", xaxt = "n", xlab = names(x$grid), ylab = "", main = g)
    graphics::axis(1, at = at, labels = x$grid[[1]])
    for (k in seq_len(nrow(m))) {
      graphics::lines(at, m[k, ], type = "b", pch = 19, cex = 0.7, col = ink[k])
      graphics::text(max(at), m[k, which.max(at)], label[k], pos = 4, cex = 0.7, col = ink[k], xpd = NA)
    }
  })
  invisible(x)
}
