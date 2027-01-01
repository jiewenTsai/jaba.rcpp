# Plots of a fit: estimates with intervals, traces, a set of fits. Uses base graphics.

# Pick elements by name: variable names (all elements) or element names; stop when the variables do not have it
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

# How many rows and columns the panels are arranged in; restored after drawing
with_panels <- function(n, draw) {
  cols <- min(3, ceiling(sqrt(n)))
  old <- graphics::par(mfrow = c(ceiling(n / cols), cols), mar = c(4, 4, 2, 1), mgp = c(2.2, 0.7, 0), las = 1)
  on.exit(graphics::par(old))
  draw()
}

plot_ink <- c(line = "#2B6CB0", band = "#90CDF4", grey = "#A0AEC0", second = "#C05621", third = "#2F855A", fourth = "#6B46C1")

# One panel per variable: points and intervals. tab has par, estimate, lower, upper
plot_intervals <- function(tab, note) {
  block <- sub("\\[.*$", "", tab$par)
  # Parameters without an index go into the same panel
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
#' iteration of [ecm()], or the draws of [gibbs()] with one colour per
#' chain.
#'
#' The intervals are those of `confint()` for an ECM fit and the quantiles of the
#' draws for Gibbs. For a plot of your own, use the numbers in `summary(fit)`.
#'
#' @param x The result of `fit(g, ecm())` or `fit(g, gibbs())`.
#' @param type `"coef"` or `"trace"`.
#' @param pars Names of variables (`"b"`) or of elements (`"b[item01]"`). The
#'   default is every parameter, without the persons, at most 9 elements for a trace.
#' @param level Level of the intervals.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @examples
#' set.seed(1)
#' library(jaba.graph)
#' m <- jaba_model({
#'   b ~ normal(0, 3, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' Y <- matrix(rbinom(800, 1, plogis(outer(rnorm(200), c(-1, 0, 0, 1), "-"))), 200)
#' g <- jaba_graph(m, jaba_data(Y))
#' f <- fit(g |> integrate_out(theta), ecm())
#' plot(f)
#' plot(f, "trace")
#' draws <- fit(g, gibbs(draws = 300, warmup = 100, chains = 2))
#' plot(draws, "trace", pars = "b")
#' @name jaba-plot
NULL

#' @rdname jaba-plot
#' @export
plot.jaba_cond_ecm <- function(x, type = c("coef", "trace"), pars = NULL, level = 0.95, ...) {
  type <- match.arg(type)
  if (type == "trace") {
    if (!is.null(pars)) stop("jaba: the trace of ecm() is the objective; `pars` is for type = \"coef\"", call. = FALSE)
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
    # The latent variables of each person are not drawn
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
  # When the burn-in was stored it is put in front, numbered so that it ends at 0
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
