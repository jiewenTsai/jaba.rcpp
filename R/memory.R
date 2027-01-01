# ---- Memory protection: estimate the large arrays of the ECM quadrature before allocation ----------
#
# The array size of the quadrature is units × nodes (× dimensions). A product grid Q = n^D grows very fast, and a
# large model can use up the memory before it does anything useful. Before the grid is built, this roughly estimates
# the bytes of the main arrays (8 bytes per double):
#   posterior weights   units × Q
#   node arrays         units × Q × D (node_values(), the adaptive grid and node_stack() all have this size)
#   rows × nodes        rows × Q of the largest child declaration (eval_decl_nodes(), log-likelihood)
# R also makes temporary copies while it computes, so this is a lower bound; the threshold is therefore only half of
# the physical memory.
# The option jaba.memory_limit_gb changes the threshold (GB); Inf turns the check off.

# Physical memory (GB): sysctl hw.memsize on macOS, MemTotal of /proc/meminfo on Linux.
# NA when it cannot be read (no check). The result is stored, so it is read only once
mem_cache <- new.env(parent = emptyenv())

physical_memory_gb <- function() {
  if (exists("gb", envir = mem_cache, inherits = FALSE)) return(get("gb", envir = mem_cache))
  gb <- NA_real_
  sys <- Sys.info()[["sysname"]]
  if (identical(sys, "Darwin")) {
    x <- tryCatch(suppressWarnings(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE)),
      error = function(e) character())
    gb <- suppressWarnings(as.numeric(x[1])) / 2^30
  } else if (file.exists("/proc/meminfo")) {
    x <- tryCatch(readLines("/proc/meminfo", warn = FALSE), error = function(e) character())
    kb <- suppressWarnings(as.numeric(gsub("[^0-9]", "", grep("^MemTotal:", x, value = TRUE)[1])))
    gb <- kb / 2^20
  }
  if (length(gb) != 1 || !is.finite(gb) || gb <= 0) gb <- NA_real_
  assign("gb", gb, envir = mem_cache)
  gb
}

# The threshold (GB): the option comes first, otherwise half of the physical memory; Inf when there is neither
memory_limit_gb <- function(physical = physical_memory_gb()) {
  opt <- getOption("jaba.memory_limit_gb")
  if (!is.null(opt)) {
    if (!is.numeric(opt) || length(opt) != 1 || is.na(opt) || opt <= 0) {
      stop("jaba: options(jaba.memory_limit_gb = ) must be one positive number (Inf turns the check off)",
        call. = FALSE)
    }
    return(as.numeric(opt))
  }
  if (is.na(physical)) Inf else 0.5 * physical
}

# Bytes of the main arrays. n_units, Q and D are doubles to avoid integer overflow
ecm_memory_estimate <- function(cm, n_units, Q, D, decls = integer()) {
  n_units <- as.numeric(n_units)
  Q <- as.numeric(Q)
  rows <- max(c(0, vapply(decls, \(k) as.numeric(cm$ir$decls[[k]]$n_rows), numeric(1))))
  c(weights = 8 * n_units * Q, node_array = 8 * n_units * Q * D, rows_by_nodes = 8 * rows * Q)
}

# Error when the estimate is above the threshold. Returns the estimated GB (invisibly)
ecm_memory_check <- function(cm, n_units, Q, D, decls = integer(), classes = FALSE) {
  est <- ecm_memory_estimate(cm, n_units, Q, D, decls)
  gb <- sum(est) / 2^30
  if (!is.finite(gb)) return(invisible(NA_real_))  # n_nodes is not a number: left to the original check to raise the error
  physical <- physical_memory_gb()
  limit <- memory_limit_gb(physical)
  if (gb <= limit) return(invisible(gb))
  rows <- est[["rows_by_nodes"]] / (8 * as.numeric(Q))
  what <- switch(names(which.max(est)),
    weights = sprintf("the unit-by-node weights, %s units x %s nodes", fmt_n(n_units), fmt_n(Q)),
    node_array = sprintf("the node array, %s units x %s nodes x %d dimensions", fmt_n(n_units), fmt_n(Q), D),
    rows_by_nodes = sprintf("the row-by-node log-likelihood, %s rows x %s nodes", fmt_n(rows), fmt_n(Q)))
  src <- if (!is.null(getOption("jaba.memory_limit_gb"))) {
    "options(jaba.memory_limit_gb)"
  } else {
    sprintf("half of the %s GB of physical memory", fmt_gb(physical))
  }
  stop(sprintf(paste0("jaba: the ECM quadrature would allocate about %s GB (largest array: %s), ",
    "above the limit of %s GB (%s). %sse gibbs() without integrate_out(), ",
    "or set options(jaba.memory_limit_gb = ...) (Inf turns the check off)."),
    fmt_gb(gb), what, fmt_gb(limit), src, if (classes) "U" else "Use fewer `n_nodes`, u"), call. = FALSE)
}

fmt_gb <- function(x) format(signif(x, 3), big.mark = ",", scientific = FALSE)
fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
