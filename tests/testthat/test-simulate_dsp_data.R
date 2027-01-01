# Tests for simulate_dsp_data() scenarios and ground truth

sim_eq <- function(...) simulate_dsp_data(scenario = "equal_audpc", return_truth = TRUE, ...)

test_that("legacy call keeps its structure, labels and values", {
  dat <- simulate_dsp_data(seed = 123)
  expect_s3_class(dat, "tbl_df")
  expect_identical(names(dat), c("treatment", "rep", "time", "y_control", "dsp_true",
                                 "severity_true", "severity"))
  expect_identical(nrow(dat), 4L * 4L * 13L)
  expect_identical(unique(dat$treatment), c("Control", "Early suppression",
                                            "Persistent suppression", "Late suppression"))
  expect_identical(dat, simulate_dsp_data())
  expect_identical(dat, simulate_dsp_data(seed = 123, scenario = "legacy"))
  # Values of the original implementation (seed = 123)
  expect_equal(dat$severity[1:3], c(0, 1.087188868, 6.028913841), tolerance = 1e-8)
  expect_equal(sum(dat$severity), 3427.83250553, tolerance = 1e-10)
  # Legacy dsp_true is the requested profile
  early <- dat[dat$treatment == "Early suppression" & dat$rep == 1, ]
  expect_equal(early$dsp_true, 156.7 * exp(-((early$time - 30)^2) / (2 * 12^2)))
})

test_that("legacy return_truth reports realized suppression", {
  lg <- simulate_dsp_data(return_truth = TRUE)
  expect_s3_class(lg, "simulate_dsp")
  expect_identical(lg$data, simulate_dsp_data())
  tc <- lg$truth_curves
  expect_equal(tc$severity_true + tc$dsp_true, tc$y_control)
  expect_true(all(lg$diagnostics$calibration$target_control == 0.70))
  expect_warning(simulate_dsp_data(rho = 0.3), "not used")
})

test_that("seeds give reproducible output and the caller's RNG is preserved", {
  a <- simulate_dsp_data(scenario = "equal_audpc", seed = 1)
  b <- simulate_dsp_data(scenario = "equal_audpc", seed = 1)
  c <- simulate_dsp_data(scenario = "equal_audpc", seed = 2)
  expect_identical(a, b)
  expect_false(identical(a$severity, c$severity))

  set.seed(42); x1 <- stats::runif(3)
  set.seed(42)
  invisible(simulate_dsp_data(scenario = "multiple_applications", block_sd = 1, rho = 0.5))
  x2 <- stats::runif(3)
  expect_identical(x1, x2)

  # seed = NULL uses the current stream
  set.seed(7); d1 <- simulate_dsp_data(scenario = "equal_audpc", seed = NULL)
  set.seed(7); d2 <- simulate_dsp_data(scenario = "equal_audpc", seed = NULL)
  expect_identical(d1, d2)
})

test_that("zero noise gives deterministic observations equal to the truth", {
  s1 <- simulate_dsp_data(scenario = "single_application", noise_sd = 0, seed = 1)
  s2 <- simulate_dsp_data(scenario = "single_application", noise_sd = 0, seed = 99)
  expect_identical(s1, s2)
  expect_equal(s1$severity, s1$severity_true)
})

test_that("data have the documented columns and dimensions", {
  times <- c(0, 7, 14, 30, 45, 60)
  d <- simulate_dsp_data(scenario = "equal_audpc", times = times, n_rep = 3)
  expect_identical(names(d), c("treatment", "rep", "plot_id", "time", "y_control",
                               "dsp_requested", "dsp_true", "severity_true", "severity"))
  expect_identical(nrow(d), 4L * 3L * length(times))
  expect_identical(length(unique(d$plot_id)), 12L)
  expect_true(all(table(d$plot_id) == length(times)))
  sa <- simulate_dsp_data(scenario = "single_application")
  expect_identical(nrow(sa), 5L * 4L * 21L)
  ma <- simulate_dsp_data(scenario = "multiple_applications")
  expect_identical(sort(unique(ma$time)), c(seq(0, 98, by = 14), 105, 112, 119))
})

test_that("true curves respect bounds, monotonicity and the DSP identity", {
  for (sc in c("equal_audpc", "single_application", "multiple_applications")) {
    s <- simulate_dsp_data(scenario = sc, return_truth = TRUE, noise_sd = 5, seed = 3)
    for (d in list(s$truth_curves, s$data)) {
      expect_true(all(d$y_control >= 0 & d$y_control <= 100))
      expect_true(all(d$severity_true >= 0 & d$severity_true <= d$y_control + 1e-12))
      expect_true(all(d$dsp_true >= -1e-12 & d$dsp_true <= d$y_control + 1e-12))
      expect_equal(d$severity_true + d$dsp_true, d$y_control, tolerance = 1e-12)
    }
    expect_true(all(s$data$severity >= 0 & s$data$severity <= 100))
    inc <- tapply(s$truth_curves$severity_true, s$truth_curves$treatment,
                  function(y) min(diff(y)))
    expect_true(all(inc >= -1e-12))
    expect_true(s$diagnostics$checks$true_curves_monotonic)
    expect_lt(s$diagnostics$checks$max_bound_violation, 1e-10)
  }
})

test_that("observations are not forced to be monotonic", {
  d <- simulate_dsp_data(scenario = "equal_audpc", noise_sd = 5, seed = 11)
  dec <- tapply(d$severity, d$plot_id, function(y) any(diff(y) < 0))
  expect_true(any(dec))
})

test_that("equal AUDPC holds within tolerance on the dense grid", {
  s <- sim_eq(noise_sd = 0)
  tm <- s$truth_metrics
  ctrl <- tm$audpc[tm$treatment == "Control"]
  trt <- tm[tm$treatment != "Control", ]
  expect_equal(trt$audpc, rep(0.5 * ctrl, 3), tolerance = 1e-8)
  expect_true(all(s$diagnostics$calibration$rel_error < 1e-8))
  expect_true(all(s$diagnostics$calibration$converged))
  expect_equal(trt$protected_area, ctrl - trt$audpc, tolerance = 1e-8)
  expect_equal(trt$relative_control, rep(0.5, 3), tolerance = 1e-8)

  s4 <- sim_eq(target_control = 0.4, noise_sd = 0)
  expect_equal(s4$truth_metrics$relative_control[-1], rep(0.4, 3), tolerance = 1e-8)
})

test_that("equal final severity is enforced when requested", {
  s <- sim_eq(equal_final = TRUE, noise_sd = 0)
  fin <- s$truth_metrics$final_severity[-1]
  expect_lt(diff(range(fin)), 1e-8)
  expect_equal(s$truth_metrics$relative_control[-1], rep(0.5, 3), tolerance = 1e-8)
  expect_true(all(s$diagnostics$calibration$final_abs_error < 1e-8))

  s2 <- sim_eq(equal_final = TRUE, final_severity = 60, noise_sd = 0)
  expect_equal(s2$truth_metrics$final_severity[-1], rep(60, 3), tolerance = 1e-8)
  expect_error(sim_eq(equal_final = TRUE, final_severity = 20), "not attainable")
})

test_that("default conceptual example has the expected descriptor ordering", {
  s <- sim_eq(noise_sd = 0)
  tm <- s$truth_metrics
  cen <- tm$centroid[match(c("Early suppression", "Persistent suppression",
                             "Late suppression"), tm$treatment)]
  expect_false(is.unsorted(cen, strictly = TRUE))
  per <- tm$persistence[tm$treatment != "Control"]
  expect_identical(tm$treatment[-1][which.max(per)], "Persistent suppression")
  mx <- tm$max_suppression[tm$treatment != "Control"]
  expect_identical(tm$treatment[-1][which.min(mx)], "Persistent suppression")
})

test_that("irregular and unequally spaced observation times are handled", {
  times <- c(0, 3, 4, 10, 21, 22, 40, 60)
  s <- sim_eq(times = times, rho = 0.8, block_sd = 1, seed = 5)
  expect_identical(sort(unique(s$data$time)), times)
  expect_identical(s$sampled_truth_metrics$treatment, s$truth_metrics$treatment)
  # unsorted input is sorted
  d <- simulate_dsp_data(scenario = "equal_audpc", times = rev(times))
  expect_identical(unique(d$time), times)
})

test_that("single and multiple applications share one intervention model", {
  args <- list(application_times = 20, times = seq(0, 80, by = 4), noise_sd = 0,
               return_truth = TRUE)
  sa <- do.call(simulate_dsp_data, c(list(scenario = "single_application"), args))
  ma <- do.call(simulate_dsp_data, c(list(scenario = "multiple_applications"), args))
  expect_equal(sa$truth_curves, ma$truth_curves)
  expect_equal(sa$data, ma$data)
  expect_equal(sa$truth_metrics, ma$truth_metrics)
})

test_that("no intervention effect before the first application", {
  s <- simulate_dsp_data(scenario = "single_application", application_times = 30,
                         times = seq(0, 80, by = 4), return_truth = TRUE)
  before <- s$truth_curves[s$truth_curves$time <= 30, ]
  expect_true(all(before$dsp_true == 0))
  expect_identical(before$severity_true, before$y_control)
  # a delayed profile has no effect before application + delay
  pr <- list(D = list(magnitude = 0.9, delay = 10, duration = 5))
  s2 <- simulate_dsp_data(scenario = "single_application", application_times = 30,
                          profiles = pr, return_truth = TRUE)
  b2 <- s2$truth_curves[s2$truth_curves$treatment == "D" & s2$truth_curves$time <= 40, ]
  expect_true(all(b2$dsp_true == 0))
})

test_that("overlapping applications stay bounded and more applications suppress more", {
  pr <- list(Full = list(magnitude = 1, duration = 30, decay = 0.01))
  s <- simulate_dsp_data(scenario = "multiple_applications",
                         application_times = c(0, 2, 4, 6, 8, 10),
                         times = seq(0, 60, by = 5), profiles = pr, return_truth = TRUE)
  tc <- s$truth_curves
  expect_true(all(tc$efficacy >= 0 & tc$efficacy <= 1))
  expect_true(all(tc$severity_true >= min(tc$y_control) - 1e-12))
  expect_lt(s$diagnostics$checks$max_bound_violation, 1e-10)

  run <- function(apps) {
    simulate_dsp_data(scenario = "multiple_applications", application_times = apps,
                      times = c(seq(0, 98, by = 14), 105, 112, 119), return_truth = TRUE,
                      noise_sd = 0)$truth_metrics
  }
  few <- run(c(0, 28, 56)); many <- run(seq(0, 98, by = 14))
  expect_true(all(many$audpc[-1] <= few$audpc[-1] + 1e-9))

  # per-treatment programmes with different numbers of applications
  pr2 <- list(Two = list(magnitude = 0.8, application_times = c(20, 40)),
              Four = list(magnitude = 0.8, application_times = c(20, 30, 40, 50)))
  s2 <- simulate_dsp_data(scenario = "multiple_applications", profiles = pr2,
                          return_truth = TRUE)
  expect_identical(s2$diagnostics$checks$n_applications_by_treatment[[1]],
                   c(Two = 2L, Four = 4L))
  tm2 <- s2$truth_metrics
  expect_lt(tm2$audpc[tm2$treatment == "Four"], tm2$audpc[tm2$treatment == "Two"])
})

test_that("truth metrics follow the functional_summary() definitions", {
  s <- sim_eq(noise_sd = 0)
  tc <- s$truth_curves
  d <- tc[tc$treatment == "Late suppression", ]
  fs <- functional_summary(d, time = "time", response = "dsp_true",
                           treatment = "treatment", threshold = 5)
  tm <- s$truth_metrics[s$truth_metrics$treatment == "Late suppression", ]
  expect_equal(tm$protected_area, fs$protected_area)
  expect_equal(tm$persistence, fs$persistence)
  expect_equal(tm$centroid, fs$centroid)
  expect_equal(tm$max_suppression, max(d$dsp_true))
  expect_equal(tm$audpc, sum(diff(d$time) * (head(d$severity_true, -1) +
                                               tail(d$severity_true, -1)) / 2))
  expect_equal(tm$final_severity, d$severity_true[nrow(d)])
  # threshold above the maximum suppression gives zero persistence
  s_hi <- sim_eq(noise_sd = 0, threshold = 200)
  expect_true(all(s_hi$truth_metrics$persistence == 0))
})

test_that("centroid and time of maximum are NA without suppression", {
  s <- sim_eq(noise_sd = 0)
  ctrl <- s$truth_metrics[s$truth_metrics$treatment == "Control", ]
  expect_true(is.na(ctrl$centroid))
  expect_true(is.na(ctrl$time_max_suppression))
  expect_equal(ctrl$protected_area, 0)
  pr <- list(None = list(magnitude = 0), Some = list(magnitude = 0.5))
  z <- simulate_dsp_data(scenario = "single_application", profiles = pr,
                         return_truth = TRUE)
  none <- z$truth_metrics[z$truth_metrics$treatment == "None", ]
  expect_true(is.na(none$centroid))
  expect_equal(none$persistence, 0)
  expect_false(is.na(z$truth_metrics$centroid[z$truth_metrics$treatment == "Some"]))
})

test_that("sampled truth matches the dense curves at the assessment times", {
  s <- simulate_dsp_data(scenario = "multiple_applications", return_truth = TRUE,
                         noise_sd = 0)
  tc <- s$truth_curves
  for (tr in unique(tc$treatment)) {
    d <- tc[tc$treatment == tr, ]
    o <- s$data[s$data$treatment == tr & s$data$rep == 1, ]
    expect_equal(o$severity_true, stats::approx(d$time, d$severity_true, o$time)$y,
                 tolerance = 1e-3)
  }
  dat1 <- s$data[s$data$rep == 1, ]
  st <- functional_summary(
    tibble::tibble(treatment = dat1$treatment, time = dat1$time, dsp_true = dat1$dsp_true),
    time = "time", response = "dsp_true", treatment = "treatment", threshold = 5)
  m <- s$sampled_truth_metrics[match(st$treatment, s$sampled_truth_metrics$treatment), ]
  expect_equal(m$protected_area, st$protected_area)
})

test_that("latent curves do not depend on the assessment schedule", {
  for (sc in c("equal_audpc", "single_application")) {
    a <- simulate_dsp_data(scenario = sc, times = seq(0, 60, by = 5),
                           time_domain = c(0, 60), return_truth = TRUE)
    b <- simulate_dsp_data(scenario = sc, times = c(0, 12, 33, 60),
                           time_domain = c(0, 60), return_truth = TRUE)
    c <- simulate_dsp_data(scenario = sc, times = c(5, 10, 50),
                           time_domain = c(0, 60), return_truth = TRUE)
    expect_identical(a$truth_curves, b$truth_curves)
    expect_identical(a$truth_curves, c$truth_curves)
    expect_identical(a$truth_metrics, b$truth_metrics)
  }
})

test_that("invalid and infeasible inputs give informative errors", {
  expect_error(simulate_dsp_data(scenario = "equal_audpc", times = c(0, 5, 5, 10)),
               "duplicated")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", times = c(0, NA, 10)), "finite")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", times = 5), "at least two")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", n_rep = 0), "n_rep")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", noise_sd = -1), "noise_sd")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", rho = 1), "rho")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", target_control = 1.2),
               "target_control")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", target_control = 0.7),
               "infeasible")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", grid_size = 100), "grid_size")
  expect_error(simulate_dsp_data(scenario = "single_application", application_times = 200),
               "within the time domain")
  expect_error(simulate_dsp_data(scenario = "single_application",
                                 profiles = list(A = list(magnitude = 1.5))),
               "proportion")
  expect_error(simulate_dsp_data(scenario = "single_application",
                                 profiles = list(Control = list(magnitude = 0.5))),
               "reserved")
  expect_error(simulate_dsp_data(scenario = "equal_audpc",
                                 control_params = list(K = 120)), "K")
  expect_error(simulate_dsp_data(scenario = "equal_audpc",
                                 control_model = function(t) 50 - t / 2),
               "non-decreasing")
  expect_error(simulate_dsp_data(scenario = "equal_audpc", times = c(0, 30, 70),
                                 time_domain = c(0, 60)), "within")
  expect_warning(simulate_dsp_data(scenario = "single_application", target_control = 0.3),
                 "equal_audpc")
})

test_that("custom and low-severity control curves work", {
  s <- simulate_dsp_data(scenario = "equal_audpc", control_params = list(K = 3),
                         return_truth = TRUE, noise_sd = 0)
  expect_true(max(s$truth_curves$y_control) <= 3)
  expect_true(all(s$truth_metrics$persistence == 0))
  expect_true(all(s$diagnostics$calibration$rel_error < 1e-8))
  g <- simulate_dsp_data(scenario = "single_application", control_model = "gompertz",
                         return_truth = TRUE)
  expect_identical(g$parameters$control_model, "gompertz")
  f <- simulate_dsp_data(scenario = "single_application",
                         control_model = function(t) 60 * stats::pnorm(t, 45, 12),
                         return_truth = TRUE)
  expect_equal(f$truth_curves$y_control[f$truth_curves$treatment == "Control"],
               60 * stats::pnorm(f$truth_curves$time[f$truth_curves$treatment == "Control"], 45, 12))
  # the default control of a long window develops within the window
  ma <- simulate_dsp_data(scenario = "multiple_applications", return_truth = TRUE)
  yc <- ma$truth_curves$y_control[ma$truth_curves$treatment == "Control"]
  expect_lt(yc[1], 2)
  expect_gt(yc[length(yc)], 70)
})

test_that("non-monotonic option allows decreasing true curves in equal_audpc", {
  s <- sim_eq(monotonic = FALSE, noise_sd = 0)
  expect_equal(s$truth_metrics$relative_control[-1], rep(0.5, 3), tolerance = 1e-8)
  tc <- s$truth_curves
  expect_equal(tc$severity_true + tc$dsp_true, tc$y_control)
  expect_false(s$diagnostics$checks$true_curves_monotonic)
})

test_that("simulated data feed functional_suppression_profiles()", {
  skip_on_cran()
  sim <- simulate_dsp_data(scenario = "equal_audpc", noise_sd = 2, n_rep = 4,
                           threshold = 5, return_truth = TRUE, seed = 123)
  fsp <- suppressMessages(suppressWarnings(functional_suppression_profiles(
    data = sim$data, reference = "Control", time = "time", response = "severity",
    treatment = "treatment", threshold = 5, k = 3
  )))
  expect_s3_class(fsp, "functional_suppression_profiles")
  expect_s3_class(summary(fsp), "summary.functional_suppression_profiles")
  expect_s3_class(plot(fsp), "ggplot")
  joined <- dplyr::inner_join(
    fsp$summary[, c("treatment", "protected_area", "max_suppression", "persistence",
                    "centroid")],
    sim$truth_metrics, by = "treatment", suffix = c("_est", "_true"))
  expect_identical(nrow(joined), 3L)
  expect_true(all(abs(joined$centroid_est - joined$centroid_true) < 5))
})
