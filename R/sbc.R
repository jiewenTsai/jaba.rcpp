# 模擬校準（simulation-based calibration） --------------------------------------------------

#' Simulation-based calibration of a fit
#'
#' Draws parameters from the prior, simulates data from them, runs the sampler
#' and records the rank of the true value among the posterior draws; `n_rep`
#' times. For a correct sampler the ranks are uniform (Talts et al., 2018). A
#' chi-square test over 10 bins is done for every element, with Holm's
#' correction. Unlike [cond_geweke()] it also works for `collapse = TRUE` and for
#' any other function that returns draws.
#'
#' The model is only a template: its data are replaced. Use a small data set
#' and proper priors that are not very wide. The draws of one fit have to be
#' nearly independent after thinning to `n_draws`. When an element mixes too
#' slowly for that, its ranks pile up at the ends even if the sampler is
#' correct; the result has a note then. Run longer in that case.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param n_rep Number of simulated data sets.
#' @param n_draws Number of draws kept of each fit (the ranks are 0 to `n_draws`).
#' @param fit A function of a model (`cm` with simulated data) that returns
#'   draws: a [cond_gibbs()] result, or a matrix with the element names as
#'   column names.
#' @param max_elem Blocks larger than this are tested through their average.
#' @param progress Print the progress.
#' @return A check (see [jaba-tables]) with one row per element: `check`,
#'   `chisq`, `ess` (the median effective sample size of a fit), `p.value`, `p.holm` and
#'   `passed` (`p.holm` above 0.01). `attr(x, "ranks")` holds the ranks, one row
#'   per data set.
#' @references Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A.
#'   (2018). Validating Bayesian inference algorithms with simulation-based
#'   calibration. arXiv:1804.06788.
#' @examples
#' \dontrun{
#' cond_sbc(cm, n_rep = 200)
#' cond_sbc(cm, fit = function(cm) cond_gibbs(cm, collapse = TRUE, n_weights = 0))
#' }
#' @export
cond_sbc <- function(cm, n_rep = 200, n_draws = 99, fit = function(cm) cond_gibbs(cm), max_elem = 10, progress = interactive()) {
  if (!inherits(cm, "jaba_cond")) stop("jaba: `cm` must come from cond_model()", call. = FALSE)
  if (!is.null(cm$cml)) stop("jaba: cond_sbc() needs the full likelihood; it is not available with cml", call. = FALSE)
  if (!is.function(fit)) stop("jaba: `fit` must be a function of the model", call. = FALSE)
  n_rep <- check_whole(n_rep, "n_rep", 20)
  n_draws <- check_whole(n_draws, "n_draws", 9)
  observed <- observed_targets(cm)
  tell <- if (progress) progress_printer(c(1, 1), n_rep, 0)
  ranks <- ess <- NULL
  for (r in seq_len(n_rep)) {
    truth <- simulate_values(cm, cm$values)
    f <- tryCatch(quiet_held(fit(sbc_model(cm, truth, observed)), r > 1), error = function(e) {
      stop(sprintf("jaba: the fit of simulated data set %d stopped: %s", r, conditionMessage(e)), call. = FALSE)
    })
    d <- if (inherits(f, "jaba_cond_gibbs")) f$draws else as.matrix(f)
    if (nrow(d) < n_draws) {
      stop(sprintf("jaba: `fit` returned %d draws, fewer than n_draws = %d", nrow(d), n_draws), call. = FALSE)
    }
    pairs <- sbc_pairs(cm, truth, d, max_elem)
    keep <- round(seq(1, nrow(d), length.out = n_draws))
    # 相同的值（離散變數）在中間隨機給名次
    row <- vapply(pairs, \(p) sum(p$draws[keep] < p$truth) + sample.int(sum(p$draws[keep] == p$truth) + 1L, 1) - 1, numeric(1))
    if (is.null(ranks)) ranks <- ess <- matrix(NA_real_, n_rep, length(pairs), dimnames = list(NULL, names(pairs)))
    ranks[r, ] <- row
    ess[r, ] <- vapply(pairs, \(p) mcmc_ess_chains(p$draws, if (inherits(f, "jaba_cond_gibbs")) f$chain), numeric(1))
    if (!is.null(tell)) tell(r)
  }
  bin <- floor(0:n_draws * 10 / (n_draws + 1))
  expected <- n_rep * tabulate(bin + 1, 10) / (n_draws + 1)
  chisq <- apply(ranks, 2, \(x) sum((tabulate(bin[x + 1] + 1, 10) - expected)^2 / expected))
  p <- stats::pchisq(chisq, 9, lower.tail = FALSE)
  p.holm <- stats::p.adjust(p, "holm")
  ess <- apply(ess, 2, stats::median, na.rm = TRUE)
  slow <- names(ess)[!is.na(ess) & ess < n_draws]
  note <- if (length(slow) > 0) {
    sprintf("Fewer than %d effective draws per fit: %s. Their ranks can look wrong for a correct sampler; use a longer run in `fit`.",
      n_draws, paste(utils::head(slow, 5), collapse = ", "))
  }
  out <- as_cond_check(data.frame(check = colnames(ranks), chisq = chisq, ess = ess, p.value = p, p.holm = p.holm, passed = p.holm > 0.01,
    row.names = NULL), title = sprintf("Simulation-based calibration: %d data sets, %d draws each", n_rep, n_draws), note = note)
  attr(out, "ranks") <- ranks
  out
}

check_whole <- function(x, name, least) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < least || x != round(x)) {
    stop(sprintf("jaba: `%s` must be one whole number, %d or more", name, as.integer(least)), call. = FALSE)
  }
  as.integer(x)
}

# 資料裡有分配的變數（反應）
observed_targets <- function(cm) {
  target <- vapply(cm$ir$decls, \(d) if (d$type == "stoch") d$target else NA_character_, character(1))
  setdiff(unique(stats::na.omit(target)), cm$est_vars)
}

# 換上模擬的反應。值的形狀照原來的資料
sbc_model <- function(cm, truth, observed) {
  observed <- setdiff(observed, cm$held_data)
  new <- lapply(stats::setNames(observed, observed), \(v) {
    old <- cm$source$data[[v]]
    x <- as.vector(truth[[v]])
    if (is.null(old) || length(old) != length(x) || anyNA(old) || !is.numeric(old)) {
      stop(sprintf("jaba: cond_sbc() cannot replace `%s` by simulated data; it must be numeric and complete in `data`", v), call. = FALSE)
    }
    old[] <- x
    old
  })
  out <- rebuild_model(cm, data = new)
  out$values[cm$held_data] <- truth[cm$held_data]
  out
}

# 每個檢查項目：真值與抽樣。元素太多的變數看平均
sbc_pairs <- function(cm, truth, draws, max_elem) {
  index <- draw_index(cm, colnames(draws))
  if (length(index) == 0) stop("jaba: no column of the draws is a variable of the model", call. = FALSE)
  out <- list()
  for (v in names(index)) {
    n <- length(truth[[v]])
    i <- index[[v]]
    ok <- free_mask(cm, v, n)[i$element]
    if (!any(ok)) next
    col <- i$column[ok]
    e <- i$element[ok]
    if (length(e) > max_elem) {
      out[[sprintf("mean(%s)", v)]] <- list(truth = mean(truth[[v]][e]), draws = rowMeans(draws[, col, drop = FALSE]))
    } else {
      for (j in seq_along(e)) out[[colnames(draws)[col[j]]]] <- list(truth = truth[[v]][e[j]], draws = draws[, col[j]])
    }
  }
  out
}
