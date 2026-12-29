# cond_equations()：每一行固定的寫法（兩種格式），以及 LaTeX 的跳脫

M <- jaba.graph::jaba_model
lines_of <- function(...) trimws(unclass(cond_equations(...)))
has_lines <- function(x, ...) for (l in c(...)) expect_true(l %in% as.character(x), info = paste(l, "|", paste(x, collapse = "\n")))

test_that("the ready-made models, unicode", {
  has_lines(lines_of(rt_model("null")),
    "logit P(y\u1d62\u2c7c = 1) = a\u1d62 (\u03b8\u2c7c \u2212 b\u1d62)",
    "lt\u1d62\u2c7c \u223c N(\u03bb\u1d62 \u2212 \u03b6\u2c7c, \u03c3\u1d62\u00b2)",
    "\u03b6\u2c7c \u223c N(cc\u00b7\u03b8\u2c7c, v)    integrated out",
    "a\u1d62 \u223c N\u207a(1, 1)", "b\u1d62 \u223c N(0, 3\u00b2)", "\u03c3\u1d62 \u223c half-t(3, 1)", "\u221av \u223c half-t(3, 1)",
    "var_speed = cc\u00b2 + v", "cor_ability_speed = cc / \u221a(cc\u00b2 + v)", "i = 1, \u2026, J    item", "j = 1, \u2026, N    person")
  has_lines(lines_of(rt_model("null", "1pl", speed_var = "fixed")), "logit P(y\u1d62\u2c7c = 1) = \u03b8\u2c7c \u2212 b\u1d62",
    "\u03b6\u2c7c \u223c N(cc\u00b7\u03b8\u2c7c, 1 \u2212 cc\u00b2)    integrated out")
  has_lines(lines_of(rt_model("cross", quantile = 0.25)),
    "lt\u1d62\u2c7c \u223c ALD(\u03bb\u1d62 \u2212 \u03b6\u2c7c \u2212 \u03c1\u1d62\u00b7\u03b8\u2c7c, \u03c3\u1d62, 0.25)    the 0.25 quantile is linear")
  expect_false(any(grepl("Priors", lines_of(rt_model("irt"), priors = FALSE))))
  expect_output(print(cond_equations(rt_model("irt"))), "^Model:\n")
})

test_that("the ready-made models, latex", {
  x <- cond_equations(rt_model("latreg", cov = "x1"), "latex")
  expect_equal(c(x[1], x[length(x)]), c("\\begin{aligned}", "\\end{aligned}"))
  has_lines(trimws(x), "\\operatorname{logit} P(y_{ij} = 1) &= a_{i} \\left(\\theta_{j} - b_{i}\\right) \\\\",
    "\\mathrm{lt}_{ij} &\\sim \\mathcal{N}(\\lambda_{i} - \\zeta_{j}, \\sigma_{i}^{2}) \\\\",
    "a_{i} &\\sim \\mathcal{N}^{+}(1, 1) \\\\", "\\sqrt{v} &\\sim \\operatorname{half-t}(3, 1) \\\\")
  # 括號與環境成對
  text <- paste(x, collapse = "\n")
  count <- \(p) lengths(regmatches(text, gregexpr(p, text)))
  expect_equal(count("[{]"), count("[}]"))
  expect_equal(count("\\\\left"), count("\\\\right"))
})

test_that("a fit and a compiled model name the items; odd names are escaped", {
  Y <- matrix(rep(c(0, 1, 1, 0, 1), 12), 20, dimnames = list(NULL, c("a&b", "50%", "q_5")))
  d <- cond_data(Y)
  cm <- cond_model(rt_model("irt"), d)
  has_lines(lines_of(cm), "i = 1, \u2026, 3    item (a&b, 50%, q_5)", "j = 1, \u2026, 20    person")
  expect_equal(unclass(cond_equations(rt_model("irt"), data = d)), unclass(cond_equations(cm)))
  expect_equal(unclass(cond_equations(cond_ecm(cm), "latex")), unclass(cond_equations(cm, "latex")))
  has_lines(lines_of(cm, "latex"), "i &= 1, \\ldots, 3 \\quad \\text{item (a\\&b, 50\\%, q\\_5)} \\\\")
  expect_equal(tex_escape("a\\b{c}~^#$"), "a\\textbackslash{}b\\{c\\}\\textasciitilde{}\\textasciicircum{}\\#\\$")
})

test_that("own models: slices, nested indexes, ordinal, counts, truncation, unknown distributions", {
  x <- lines_of(M({
    a ~ lognormal(0, 0.5, dim = J)
    cut ~ normal(0, 2, dim = c(J, 3)) |> ordered()
    mu ~ flat()
    s ~ half_t(3, 1)
    gam ~ normal(0, s, dim = c(N, D))
    theta ~ normal(mu, 1, dim = N) |> quadrature()
    y ~ ordered_logistic(a[item] * (theta[person] - gam[person, testlet[item]]), cut[item, ], observed = TRUE)
  }))
  has_lines(x, "logit P(y\u1d62\u2c7c \u2264 k) = cut\u1d62\u2096 \u2212 a\u1d62 (\u03b8\u2c7c \u2212 gam[j,testlet(i)])", "p(\u03bc) \u221d 1",
    "cut\u1d62\u2096 \u223c N(0, 2\u00b2)    increasing", "gam\u2c7c\u2097 \u223c N(0, s\u00b2)", "a\u1d62 \u223c LogNormal(0, 0.5\u00b2)", "k = 1, \u2026, 3    category step")
  x <- lines_of(M({
    L ~ normal(0, 1, dim = c(J, 2), lower = 0)
    F ~ normal(0, 1, dim = c(N, 2)) |> quadrature()
    d ~ student_t(3, 0, 2.5, dim = J)
    st ~ normal(0, 1, dim = c(J, K))
    y ~ partial_credit(sum(L[item, ] * F[person, ]) - d[item], st[item, ], observed = TRUE)
  }), "latex")
  has_lines(x, "\\log\\left(P(y_{ij} = k + 1) / P(y_{ij} = k)\\right) &= \\sum_{l}\\left(L_{il} \\, F_{jl}\\right) - d_{i} - \\mathrm{st}_{ik} \\\\")
  x <- lines_of(M({
    b0 ~ normal(0, 10)
    g ~ normal(0, 1, dim = G)
    s ~ exponential(2)
    n ~ poisson(log = b0 + g[school], observed = TRUE)
    w ~ shash(b0, s, 0.5, 1, observed = TRUE)
    z ~ normal(b0, s, lower = 0, upper = 5, observed = TRUE)
    p ~ bernoulli(probit = b0, observed = TRUE)
  }))
  has_lines(x, "s \u223c Exponential(2)    rate")
  expect_true(any(grepl("Poisson(exp(b\u2080 + g", x, fixed = TRUE)))
  expect_true(any(grepl("shash(b\u2080, s, 0.5, 1)", x, fixed = TRUE)))
  expect_true(any(grepl("N(b\u2080, s\u00b2) T(0, 5)", x, fixed = TRUE)))
  expect_true(any(grepl("\u03a6\u207b\u00b9(P(p", x, fixed = TRUE)))
})

test_that("subtraction, division and powers keep their brackets", {
  x <- lines_of(M({
    a ~ normal(0, 1)
    b ~ normal(0, 1)
    y ~ normal(a - (b - 1) - (a + b) * 2 / (a * b) + (a - b)^2 - (-a)^3, 1, observed = TRUE)
  }))
  expect_true(any(grepl("N(a \u2212 (b \u2212 1) \u2212 (a + b)\u00b72 / (a\u00b7b) + (a \u2212 b)\u00b2 \u2212 (\u2212a)^3, 1)", x, fixed = TRUE)))
})

test_that("every distribution of the language is written", {
  table <- jaba.graph::dsl_dist_table()
  for (d in setdiff(names(table), c("mixture"))) {
    args <- table[[d]]$args
    call <- as.call(c(as.name(d), rep(list(0.5), min(length(args), 3))))
    model <- structure(list(expr = call("{", call("~", quote(q), call)), env = globalenv()), class = "jaba_dsl")
    for (f in c("unicode", "latex")) expect_true(any(grepl("q", cond_equations(model, f))), info = d)
  }
  expect_error(cond_equations(3), "needs a model")
})
