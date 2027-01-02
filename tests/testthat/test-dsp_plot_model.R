# functional_suppression_profiles(curve_model = "plot") and persistence_rule

plot_trial <- function(seed = 1, sd = 1.5, n_rep = 4, times = seq(0, 60, 7.5)) {
  simulate_dsp_data(scenario = "equal_audpc", times = times, n_rep = n_rep,
                    noise_sd = sd, seed = seed, return_truth = TRUE)
}

fit_pm <- function(d, ..., curve_model = "plot", k = 2) {
  suppressMessages(suppressWarnings(functional_suppression_profiles(
    d, reference = "Control", plot_id = "plot_id", curve_model = curve_model, k = k,
    n_draws = 300, ...)))
}

sim <- plot_trial()
pm <- fit_pm(sim$data, block = "rep")

test_that("linear persistence adds the part of the crossing intervals above the threshold", {
  f <- r4pde:::time_above_internal
  expect_equal(f(c(0, 10, 20), c(0, 10, 0), 5), 0)
  expect_equal(f(c(0, 10, 20), c(0, 10, 0), 5, "linear"), 10)
  # irregular times, a gap below the threshold and a point on it
  t <- c(0, 4, 10, 12, 20)
  y <- c(0, 8, 2, 5, 9)
  expect_equal(f(t, y, 4, "linear"), 4 * 4 / 8 + 6 * 4 / 6 + 2 * 1 / 3 + 8)
  # never above, always above, threshold reached but not exceeded
  expect_equal(f(t, rep(1, 5), 4, "linear"), 0)
  expect_equal(f(t, rep(9, 5), 4, "linear"), 20)
  expect_equal(f(t, rep(4, 5), 4, "linear"), 0)
  d <- data.frame(time = t, treatment = "A", DSP = y)
  expect_equal(functional_summary(d, threshold = 4)$persistence, f(t, y, 4))
  expect_equal(functional_summary(d, threshold = 4, persistence_rule = "linear")$persistence,
               f(t, y, 4, "linear"))
})

test_that("the matrix versions agree with the single-curve definitions", {
  set.seed(1)
  t <- sort(runif(15, 0, 50))
  S <- matrix(rnorm(15 * 20, 3, 5), 15)
  S[3, 2] <- 4; S[4, 2] <- 4
  expect_equal(r4pde:::.dsp_persistence_cols(t, S, 4),
               apply(S, 2, function(y) r4pde:::time_above_internal(t, y, 4, "linear")))
  expect_equal(r4pde:::.dsp_trapz_cols(t, S),
               apply(S, 2, function(y) r4pde:::trapz_vec_internal(t, y)))
  # centroid of the positive part, with the crossings of zero added as points
  by_hand <- apply(S, 2, function(y) {
    i <- which(head(y, -1) * tail(y, -1) < 0)
    z <- t[i] + diff(t)[i] * y[i] / (y[i] - y[i + 1])
    o <- order(c(t, z))
    x <- c(t, z)[o]
    p <- pmax(c(y, 0 * z)[o], 0)
    r4pde:::trapz_vec_internal(x, x * p) / r4pde:::trapz_vec_internal(x, p)
  })
  expect_equal(r4pde:::.dsp_centroid_cols(t, S), by_hand)
})

test_that("the default curve model ignores the new arguments", {
  a <- fit_pm(sim$data, block = "rep", curve_model = "contrast")
  expect_identical(a$parameters$curve_model, "contrast")
  expect_false(any(grepl("_lower$|_upper$", names(a$summary_table))))
  expect_identical(unique(a$summary_table$curve_source), "observed")
  fs <- functional_summary(a$contrast, time = "time", treatment = "treatment", threshold = 5)
  expect_equal(a$summary$persistence, fs$persistence)
  b <- fit_pm(sim$data, block = "rep", curve_model = "contrast", persistence_rule = "linear")
  expect_true(all(b$summary$persistence >= a$summary$persistence))
  same <- setdiff(names(a$summary), "persistence")
  expect_equal(as.data.frame(a$summary)[same], as.data.frame(b$summary)[same])
  expect_equal(a$dsp_curves$curves, b$dsp_curves$curves)
})

test_that("the curves are differences of population-level predictions", {
  m <- pm$dsp_curves$gam
  expect_s3_class(m, "gam")
  expect_identical(family(m)$family, "gaussian")
  expect_equal(nrow(model.frame(m)), nrow(sim$data))
  g <- pm$dsp_curves$grid
  one <- function(l) as.numeric(predict(m, data.frame(
    time = g, treatment = l, block = "1", unit = m$model$unit[1]),
    exclude = c("s(block)", "s(unit)")))
  cv <- pm$dsp_curves$curves
  for (l in unique(cv$treatment)) {
    z <- cv[cv$treatment == l, ]
    expect_equal(100 * z$mu, one("Control") - one(l), tolerance = 1e-8)
    expect_true(all(z$mu_lower < z$mu & z$mu < z$mu_upper))
  }
})

test_that("the plot-level model recovers the true descriptors", {
  tab <- pm$summary_table
  tr <- sim$truth_metrics
  i <- match(tab$treatment[!tab$reference], tr$treatment)
  tab <- tab[!tab$reference, ]
  expect_lt(max(abs(tab$protected_area / tr$protected_area[i] - 1)), 0.1)
  expect_lt(max(abs(tab$persistence - tr$persistence[i])), 4)
  expect_lt(max(abs(tab$centroid - tr$centroid[i])), 2)
})

test_that("the summary table describes the fitted curves with their limits", {
  tab <- pm$summary_table
  expect_identical(unique(tab$curve_source), "smoothed")
  tt <- tab[!tab$reference, ]
  for (v in c("protected_area", "persistence", "centroid")) {
    expect_true(all(tt[[paste0(v, "_lower")]] < tt[[v]] & tt[[v]] < tt[[paste0(v, "_upper")]]))
    expect_true(is.na(tab[[paste0(v, "_lower")]][tab$reference]))
  }
  expect_false("max_suppression_lower" %in% names(tab))
  expect_equal(tt$persistence, pm$summary$persistence[match(tt$treatment, pm$summary$treatment)])
  obs <- summary_dsp_table(pm, curve_source = "observed")
  expect_false("persistence_lower" %in% names(obs))
  # conventional outcomes do not depend on the curve model
  b <- fit_pm(sim$data, block = "rep", curve_model = "contrast")$summary_table
  o <- match(b$treatment, obs$treatment)
  expect_equal(obs$audpc[o], b$audpc)
  expect_equal(obs$max_suppression[o], b$max_suppression)
})

test_that("negative suppression is kept in the plot-level model", {
  d <- sim$data
  worse <- d$treatment == "Late suppression"
  d$severity[worse] <- d$y_control[worse] * 1.15
  x <- fit_pm(d, block = "rep")
  expect_true(any(x$dsp_curves$curves$mu < 0))
  tab <- summary_dsp_table(x, curve_source = "observed")
  a <- x$conventional$scalar$audpc
  expect_equal(tab$protected_area[tab$treatment == "Late suppression"],
               unname(tab$audpc[tab$reference] - tab$audpc[tab$treatment == "Late suppression"]))
  expect_lt(tab$protected_area[tab$treatment == "Late suppression"], 0)
})

test_that("the centroid has no interval when the area may be zero", {
  d <- sim$data
  null <- d$treatment == "Late suppression"
  set.seed(3)
  d$severity[null] <- pmax(0, d$y_control[null] + rnorm(sum(null), 0, 3))
  tab <- fit_pm(d, block = "rep")$summary_table
  r <- tab[tab$treatment == "Late suppression", ]
  expect_true(r$protected_area_lower < 0 && r$protected_area_upper > 0)
  expect_true(is.na(r$centroid_lower) && is.na(r$centroid_upper))
})

test_that("the limits of the centroid stay within the observation period", {
  # weak suppression: the area differs from zero, but is close to it in some draws
  times <- c(0, 7, 14, 21, 35)
  d <- expand.grid(time = times, rep = 1:4, treatment = c("Control", "Good", "Weak"),
                   stringsAsFactors = FALSE)
  d$plot_id <- paste(d$treatment, d$rep)
  s <- list(Control = rep(0, 5), Good = c(5, 15, 25, 35, 45), Weak = c(0, 2, 4, 8, 12))
  noise <- function(seed) { set.seed(seed); rnorm(nrow(d), 0, 5) }
  base <- c(20, 30, 40, 50, 70)[match(d$time, times)] -
    mapply(function(l, t) s[[l]][match(t, times)], d$treatment, d$time)
  for (seed in 1:12) {
    d$severity <- base + noise(seed)
    tab <- fit_pm(d, block = "rep", k = 1)$summary_table
    w <- tab[tab$treatment == "Weak", ]
    lim <- unlist(tab[c("centroid_lower", "centroid_upper")])
    expect_true(all(is.na(lim) | (lim >= 0 & lim <= 35)))
    expect_false(is.na(tab$centroid_lower[tab$treatment == "Good"]))
    expect_identical(is.na(w$centroid_lower), w$protected_area_lower <= 0 || is.na(w$centroid))
  }
})

test_that("results are reproducible and leave the random stream untouched", {
  set.seed(42); u <- runif(1)
  set.seed(42)
  again <- fit_pm(sim$data, block = "rep")
  expect_identical(runif(1), u)
  expect_identical(again$summary_table, pm$summary_table)
  other <- fit_pm(sim$data, block = "rep", seed = 2)
  expect_equal(other$summary_table$persistence, pm$summary_table$persistence)
  expect_false(identical(other$summary_table$persistence_lower, pm$summary_table$persistence_lower))
  wide <- fit_pm(sim$data, block = "rep", conf_level = 0.99)$summary_table
  expect_true(all(wide$persistence_lower <= pm$summary_table$persistence_lower, na.rm = TRUE))
})

test_that("proportions and percentages give the same analysis", {
  d <- sim$data
  d$severity <- d$severity / 100
  x <- fit_pm(d, block = "rep", threshold = 0.05)
  a <- x$summary_table
  b <- pm$summary_table[match(a$treatment, pm$summary_table$treatment), ]
  expect_equal(a$persistence, b$persistence, tolerance = 1e-3)
  expect_equal(100 * a$protected_area, b$protected_area, tolerance = 1e-3)
  expect_equal(x$dsp_curves$curves$mu, pm$dsp_curves$curves$mu, tolerance = 1e-3)
})

test_that("designs without blocks, subsamples and missing assessments are accepted", {
  crd <- fit_pm(sim$data)
  expect_false(grepl("block", crd$dsp_curves$settings$formula))
  expect_true(grepl("s\\(unit", crd$dsp_curves$settings$formula))
  by_block <- suppressMessages(suppressWarnings(functional_suppression_profiles(
    sim$data, reference = "Control", block = "rep", curve_model = "plot", k = 2, n_draws = 300)))
  expect_equal(by_block$summary_table$persistence, pm$summary_table$persistence, tolerance = 1e-4)
  twice <- rbind(transform(sim$data, severity = severity + 1),
                 transform(sim$data, severity = severity - 1))
  expect_equal(fit_pm(twice, block = "rep")$summary_table$persistence,
               pm$summary_table$persistence, tolerance = 1e-4)
  d <- sim$data
  d$severity[c(5, 40, 77)] <- NA
  expect_true(all(is.finite(fit_pm(d, block = "rep")$summary$persistence)))
})

test_that("several environments are analysed one by one", {
  d <- rbind(cbind(env = "E1", sim$data), cbind(env = "E2", plot_trial(seed = 2)$data))
  x <- fit_pm(d, block = "rep", environment = "env", by_environment = TRUE)
  expect_s3_class(x, "functional_suppression_profiles_list")
  expect_equal(x$E1$summary_table$persistence, pm$summary_table$persistence)
  expect_error(fit_pm(d, block = "rep", environment = "env"), "one trial at a time")
})

test_that("invalid requests stop with a clear message", {
  f <- function(d = sim$data, ...) suppressMessages(functional_suppression_profiles(
    d, reference = "Control", curve_model = "plot", ...))
  expect_error(f(), "needs `block` or `plot_id`")
  expect_error(f(plot_id = "plot_id", gamma = 1), "not used by .*gamma")
  expect_error(f(plot_id = "plot_id", contrast = "relative"), "not used by .*contrast")
  expect_error(f(plot_id = "plot_id", conf_level = 95), "conf_level")
  expect_error(f(plot_id = "plot_id", n_draws = 10), "n_draws")
  expect_error(f(sim$data[sim$data$rep == 1, ], plot_id = "plot_id"), "two plots per treatment")
  expect_error(f(sim$data[sim$data$time %in% c(0, 30, 60), ], plot_id = "plot_id"),
               "four assessment times")
})

test_that("unequal residual variance gives a warning", {
  d <- sim$data
  set.seed(1)
  d$severity <- pmax(0, d$severity_true + rnorm(nrow(d)) * (0.2 + 0.08 * d$severity_true))
  expect_warning(suppressMessages(functional_suppression_profiles(
    d, reference = "Control", plot_id = "plot_id", curve_model = "plot", k = 2)), "residual SD")
})

test_that("the plots accept the plot-level model", {
  p <- plot(pm, type = "profiles", show_points = TRUE)
  built <- ggplot2::ggplot_build(p)
  band <- built$data[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomRibbon"), NA))]]
  expect_gt(max(band$ymax), 1) # in the units of severity, as the observed points
  s <- plot(pm, type = "summary", show_centroid = TRUE)
  expect_match(attr(s, "caption"), "GAM of plot severities")
  expect_no_match(attr(s, "caption"), "bounded at zero")
  expect_s3_class(plot(pm, type = "dendrogram"), "ggplot")
  expect_output(print(pm), "GAM of plot severities")
})

test_that("the centroid describes the positive part of the curve", {
  cen <- function(y, t = c(0, 10, 20, 30), ...) functional_summary(
    data.frame(time = t, treatment = "A", DSP = y), ...)$centroid
  # -5 for 10 days, then +6 for 10 days: with negative weights the ratio would be 65
  expect_equal(cen(c(-5, -5, 6, 6), c(0, 10, 10 + 1e-9, 20), positive_only = FALSE), 15,
               tolerance = 1e-6)
  # negative net area, with a period of suppression
  expect_equal(cen(c(0, 5, -5, -20), positive_only = FALSE), 10)
  # no suppression, or none above the threshold
  expect_true(is.na(cen(c(0, -5, -10, -10), positive_only = FALSE)))
  expect_true(is.na(cen(c(0, 3, 4, 2), positive_only = FALSE, threshold = 5)))
  expect_false(is.na(cen(c(0, 3, 6, 2), positive_only = FALSE, threshold = 5)))
  # without negative values both settings agree, also with unordered or missing values
  expect_equal(cen(c(1, 5, 10, 5), positive_only = FALSE), cen(c(1, 5, 10, 5)))
  expect_equal(cen(c(5, 1, NA, 10), c(10, 0, 15, 20), positive_only = FALSE),
               cen(c(1, 5, 10), c(0, 10, 20)))
  # the default is unchanged: negative values are set to zero first
  expect_equal(cen(c(0, 0, 0, 7)), 30)
  expect_equal(cen(c(0, -5, 10, 5)), cen(c(0, 0, 10, 5)))
})

test_that("a treatment that increases disease has no centroid", {
  d <- sim$data
  worse <- d$treatment == "Late suppression"
  set.seed(4)
  d$severity[worse] <- pmin(100, 1.3 * d$y_control[worse] + rnorm(sum(worse), 0, 1.5))
  fit <- fit_pm(d, block = "rep")
  for (source in c("smoothed", "observed")) {
    tab <- summary_dsp_table(fit, curve_source = source)
    r <- tab[tab$treatment == "Late suppression", ]
    expect_lt(r$protected_area, 0)
    expect_true(is.na(r$centroid))
    expect_false(is.na(r$mean_rank))
    expect_false(anyNA(tab$centroid[!tab$reference & tab$treatment != "Late suppression"]))
  }
  r <- fit$summary_table[fit$summary_table$treatment == "Late suppression", ]
  expect_true(is.na(r$centroid_lower) && is.na(r$centroid_upper))
  p <- plot(fit, type = "summary", show_centroid = TRUE)
  expect_match(attr(p, "caption"), "does not exceed the threshold")
})
