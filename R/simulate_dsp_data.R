#' Simulate Disease Suppression Profile data
#'
#' @description
#' Simulates disease progress data for an untreated control and several
#' treatments, for demonstrating and evaluating functional analysis with
#' Disease Suppression Profiles (DSPs). Four scenarios are available:
#'
#' * `"legacy"` (default): the original example dataset of r4pde, unchanged.
#' * `"equal_audpc"`: early, persistent and late suppression profiles whose
#'   realized disease curves have the same area under the disease progress curve
#'   (AUDPC), and optionally the same final severity.
#' * `"single_application"`: one intervention with contrasting residual
#'   profiles.
#' * `"multiple_applications"`: a programme of interventions at regular or
#'   irregular times.
#'
#' All scenarios are illustrative phenomenological simulators. Their parameters
#' are not validated fungicide pharmacokinetics, degradation rates or
#' experimentally estimated residual activity, and the simulated profiles are
#' not an epidemiological model of any particular pathosystem.
#'
#' @details
#' ## Units and definitions
#' Disease severity is in percent (0--100) and disease suppression in
#' percentage points (pp). Time is in days. For treatment \eqn{j}, with
#' \eqn{y_c(t)} the true untreated severity and \eqn{y_j(t)} the true treated
#' severity after all biological constraints,
#' \deqn{DSP_j(t) = y_c(t) - y_j(t),}
#' \deqn{AUDPC_j = \int y_j(t)\,dt, \qquad
#'   ProtectedArea_j = \int DSP_j(t)\,dt = AUDPC_c - AUDPC_j,}
#' and the relative control is \eqn{1 - AUDPC_j / AUDPC_c}. Two treatments with
#' the same AUDPC therefore have the same protected area and the same relative
#' control, whatever the timing of their suppression: the scalar summarises the
#' area under the DSP and not its shape. The `"equal_audpc"` scenario is built to
#' show this.
#'
#' In the new scenarios the data distinguish
#' * `dsp_requested`: the suppression profile asked for before constraints;
#' * `severity_true`: the true treated severity after the constraints
#'   \eqn{0 \le y_j(t) \le y_c(t) \le 100} and, when `monotonic = TRUE`,
#'   non-decreasing \eqn{y_j};
#' * `dsp_true = y_control - severity_true`, the realized suppression, so that
#'   `severity_true + dsp_true == y_control` holds at every time.
#'
#' ## Untreated control
#' `control_model = "logistic"` uses \eqn{y_c(t) = K / (1 + e^{-r (t - t_{50})})}
#' and `"gompertz"` uses \eqn{y_c(t) = K e^{-e^{-r (t - t_{50})}}} (with
#' \eqn{t_{50}} the inflection time). Parameters not given in `control_params`
#' (`K`, `r`, `t50`) scale with the time domain \eqn{[t_0, t_1]} of span
#' \eqn{s = t_1 - t_0}: `K = 78`, `t50 = t0 + 35 s / 60` and `r = 0.13 * 60 / s`
#' (logistic) or `r = 0.10 * 60 / s` (Gompertz). For the default 60-day window
#' this is the control of the legacy dataset, and longer windows (such as the
#' 119 days of the multiple-application example) get a slower epidemic that
#' still develops within the window. `control_model` can also be a function of
#' time returning severity in 0--100, which must be non-decreasing when
#' `monotonic = TRUE`.
#'
#' ## Equal AUDPC scenario
#' Each treatment requests a suppression profile \eqn{A_j g_j(t)}, where
#' \eqn{g_j} is a flat-topped bump with maximum 1: a Gaussian rise of standard
#' deviation `sd_left` up to `start`, a plateau from `start` to `end`, and a
#' Gaussian decline of standard deviation `sd_right` after `end`. The realized
#' curve is \eqn{y_j(t) = \max_{s \le t} \max(0, y_c(s) - A_j g_j(s))} when
#' `monotonic = TRUE` (disease cannot be removed once present, so the
#' treated curve is held until the control catches up) and
#' \eqn{\min(y_c, \max(0, y_c - A_j g_j))} otherwise. The amplitude \eqn{A_j} is
#' calibrated by deterministic root finding (`stats::uniroot()` on
#' \eqn{\log A_j}) so that the realized AUDPC, computed after the constraints on
#' a dense reference grid, equals \eqn{(1 - c) AUDPC_c} for `target_control` =
#' \eqn{c}. The realized AUDPC is non-decreasing in \eqn{A_j}, so the root is
#' unique where it exists. The requested peak \eqn{A_j} is limited to 20 times
#' the maximum control severity; a larger amplitude would let the far tails of
#' \eqn{g_j} rather than its bump shape the realized profile. Calibration is
#' accepted only when the relative error
#' is below `1e-8`; otherwise, and when the target cannot be reached by any
#' amplitude, the function stops with an informative error.
#'
#' With `equal_final = TRUE` the right-hand width `sd_right` of every profile
#' is calibrated as well, in an outer root search, so that all treatments also
#' reach the same final severity (absolute tolerance `1e-8` pp). The common
#' value is `final_severity`, or, when `NULL`, the midpoint of the interval of
#' final severities that every profile can attain. The attainable interval is
#' reported in the error when the requested value is infeasible.
#'
#' The default shapes (in fractions of the span \eqn{s}) are early: plateau at
#' \eqn{0.5 s}, `sd_left` \eqn{0.133 s}, `sd_right` \eqn{0.1 s}; persistent:
#' plateau from \eqn{0.367 s} to \eqn{0.95 s}, `sd_left` \eqn{0.1 s}, `sd_right`
#' \eqn{0.133 s}; late: plateau at \eqn{0.833 s}, `sd_left` \eqn{0.2 s},
#' `sd_right` \eqn{0.167 s}. The default `target_control` of the scenario is
#' 0.5 rather than 0.7: under the monotonicity constraint the early profile
#' cannot remove 70% of the control AUDPC while keeping its suppression early
#' (the control has little disease to suppress early in the epidemic), and the
#' calibration reports 0.7 as infeasible for that shape. The realized
#' descriptors are checked after calibration; for the default shapes the
#' centroids are ordered early < persistent < late and the persistent profile
#' has the longest time above the default threshold. A warning is given if the
#' default labels do not match the realized descriptors.
#'
#' ## Intervention scenarios
#' Single and multiple applications share one model. Each application at time
#' \eqn{a_k} has an effect \eqn{e_k(t) \in [0, 1]}, a fractional reduction of
#' the rate of epidemic progress: zero until \eqn{a_k + } `delay`, a linear rise
#' over `onset` days to `magnitude`, a plateau of `duration` days and an
#' exponential decline at rate `decay` (per day). Effects of several
#' applications are combined by independent action,
#' \eqn{E(t) = 1 - \prod_k (1 - e_k(t))}, which is bounded by 1 however many
#' effects overlap. The treated epidemic runs on a slowed clock,
#' \deqn{\tau(t) = t - \int_{t_0}^{t} E(u)\,du, \qquad y_j(t) = y_c(\tau(t)),}
#' which for an autonomous control (logistic, Gompertz) is the solution of the
#' control's growth equation with its rate multiplied by \eqn{1 - E(t)}. So the
#' treated curve equals the control before the first effect, is non-decreasing
#' whenever the control is, never exceeds the control and never falls below
#' the initial severity, and catches up with the control once the effect has
#' waned (the DSP then declines). No constraint is needed, so
#' `dsp_requested` equals `dsp_true` in these scenarios. The multiple-application
#' scenario with one application is identical to the single-application
#' scenario with the same parameters. The profile of a programme is the
#' realized suppression of the complete programme; it is not a causal
#' decomposition of the contribution of each application.
#'
#' ## Observation model
#' Observed severity is
#' \deqn{severity_{jbt} = \min(100, \max(0, y_j(t) + u_b + \varepsilon_{jbt})),}
#' with block (replicate) effects \eqn{u_b \sim N(0, block\_sd^2)} shared by
#' all treatments of a block, and plot-level errors with standard deviation
#' `noise_sd` and continuous-time AR(1) correlation
#' \eqn{cor(\varepsilon_{t}, \varepsilon_{t'}) = rho^{|t - t'|}}, with `rho`
#' the correlation between assessments one day apart, so irregular assessment
#' intervals are handled. Truncation to 0--100 makes the observation error
#' non-Gaussian and biased near the bounds (positive near 0, negative near 100).
#' Monotonicity is not imposed on the observations. Random numbers are drawn in
#' a fixed order (block effects, then plot errors), also when their standard
#' deviations are zero, so runs with the same seed and different `noise_sd`
#' share the same standardized errors.
#'
#' ## Ground truth
#' With `return_truth = TRUE`, the true curves are evaluated on a dense
#' reference grid of `grid_size` equally spaced times over the time domain plus
#' the landmarks of the profiles (plateau limits, application, onset and
#' decline times). The grid does not depend on `times`, so changing the
#' assessment schedule with a fixed `time_domain` leaves the continuous truth
#' unchanged. `truth_metrics` are computed from the dense curves and
#' `sampled_truth_metrics` from the noise-free curves at the assessment times,
#' so estimation error can be split into a sampling-schedule part and a
#' measurement-and-estimation part. Both use [functional_summary()] (trapezoidal
#' integration, time above threshold summed over intervals with both ends above
#' the threshold, and the centroid \eqn{\int t\,DSP / \int DSP}), as
#' [functional_suppression_profiles()] does. The centroid and the time of
#' maximum suppression are `NA` for a profile without suppression. AUDPC
#' equality holds for the dense truth; trapezoidal AUDPCs on a sparse
#' assessment schedule differ slightly between treatments (see
#' `sampled_truth_metrics`).
#'
#' ## Legacy scenario
#' `scenario = "legacy"` reproduces the original dataset (identical output for
#' `simulate_dsp_data(seed = 123)`). Only `times`, `n_rep` and `noise_sd` are
#' used. In its data `dsp_true` is the requested (unconstrained) profile, and
#' `severity_true` is constrained on the assessment grid, so
#' `severity_true + dsp_true` does not equal `y_control` where the constraints
#' bind, and the nominal 70% AUDPC reduction is not the realized one. With
#' `return_truth = TRUE` the truth components use the definitions of the new
#' scenarios (`dsp_true` realized) and report the realized values.
#'
#' @param seed Integer seed, or `NULL` to use the current random stream. The
#'   caller's random stream is restored afterwards.
#' @param scenario One of `"legacy"` (default), `"equal_audpc"`,
#'   `"single_application"` or `"multiple_applications"`.
#' @param times Assessment times (days). Default depends on the scenario:
#'   `seq(0, 60, by = 5)` for `"legacy"` and `"equal_audpc"`, `seq(0, 80, by = 4)`
#'   for `"single_application"` and `c(seq(0, 98, by = 14), 105, 112, 119)` for
#'   `"multiple_applications"`. Must be finite and unique.
#' @param n_rep Number of replicates (blocks) per treatment.
#' @param control_model `"logistic"` (default), `"gompertz"` or a function of
#'   time returning untreated severity (percent).
#' @param control_params Named list with any of `K` (maximum severity,
#'   percent), `r` (rate, per day) and `t50` (midpoint or inflection, days).
#'   Missing values take the time-scaled defaults described in Details.
#' @param application_times Application times (days) for the intervention
#'   scenarios. Default `t0 + 0.25 * span` for `"single_application"` and
#'   `seq(t0, t0 + 0.85 * span, by = 14)` for `"multiple_applications"`. A
#'   profile can carry its own `application_times`, for programmes with
#'   different numbers or timings of applications.
#' @param profiles Optional named list of treatment profiles (names are the
#'   treatment labels). For `"equal_audpc"` each element is a list with
#'   `start`, `end`, `sd_left` and `sd_right` (days). For the intervention
#'   scenarios each element is a list with `magnitude` (0--1), `delay`,
#'   `onset`, `duration` (days), `decay` (per day) and optionally
#'   `application_times`; missing elements take the values `delay = 0`,
#'   `onset = 2`, `duration = 7`, `decay = 0.1`. `NULL` uses the default
#'   profiles of the scenario.
#' @param target_control Target relative control (proportion between 0 and 1)
#'   for `"equal_audpc"`: every treatment has AUDPC equal to
#'   `(1 - target_control)` times the control AUDPC. Default `0.5` (see Details).
#' @param equal_final Logical; for `"equal_audpc"`, also calibrate the profiles
#'   to a common final severity. Default `FALSE`.
#' @param final_severity Common final severity (percent) when
#'   `equal_final = TRUE`; `NULL` takes the midpoint of the attainable interval.
#' @param noise_sd Standard deviation of plot-level measurement error
#'   (percentage points).
#' @param block_sd Standard deviation of block effects (percentage points).
#' @param rho Correlation between plot-level errors of assessments one day apart
#'   (0 <= rho < 1); `0` gives independent errors.
#' @param threshold Suppression threshold (pp) for the persistence descriptor in
#'   the truth metrics.
#' @param monotonic Logical; if `TRUE` (default) true disease curves are
#'   non-decreasing.
#' @param return_truth Logical; if `TRUE`, return a list with the data and the
#'   ground truth. Default `FALSE` returns the data only.
#' @param time_domain Optional length-2 numeric time domain of the true curves;
#'   default `range(times)`. Fix it to compare assessment schedules over the
#'   same continuous truth.
#' @param grid_size Number of equally spaced points of the dense reference grid
#'   (at least 1001). Default `2001`.
#'
#' @return With `return_truth = FALSE`, a tibble in long format. For
#'   `"legacy"`, columns `treatment`, `rep`, `time`, `y_control`, `dsp_true`,
#'   `severity_true` and `severity`, as before. For the new scenarios, columns
#'   `treatment`, `rep`, `plot_id`, `time`, `y_control`, `dsp_requested`,
#'   `dsp_true`, `severity_true` and `severity` (observed).
#'
#'   With `return_truth = TRUE`, a list of class `"simulate_dsp"` with
#'   * `data`: the tibble above;
#'   * `truth_curves`: dense true curves per treatment (`treatment`, `time`,
#'     `y_control`, `dsp_requested`, `dsp_true`, `severity_true`, and
#'     `efficacy` \eqn{E(t)} in the intervention scenarios);
#'   * `truth_metrics`, `sampled_truth_metrics`: one row per treatment with
#'     `final_severity`, `audpc`, `relative_control`, `protected_area`,
#'     `max_suppression`, `time_max_suppression`, `persistence` and
#'     `centroid`, from the dense curves and from the noise-free curves at
#'     `times`;
#'   * `parameters`: the resolved inputs, control parameters and profile
#'     parameters (including calibrated amplitudes);
#'   * `diagnostics`: a list with `calibration` (per treatment: target and
#'     realized AUDPC and relative control, absolute and relative calibration
#'     errors, final severity and its target, amplitude, convergence and
#'     iterations) and `checks` (one row: maximum bound violation, maximum
#'     identity error, monotonicity, maximum AUDPC and final-severity
#'     differences among treatments, number of assessment times and of
#'     applications, grid size, tolerance, overall convergence).
#'
#' @seealso [functional_suppression_profiles()], [functional_contrast()],
#'   [functional_summary()]
#'
#' @examples
#' # Original example dataset
#' dat <- simulate_dsp_data(seed = 123)
#' head(dat)
#'
#' # Equal AUDPC, different temporal profiles
#' sim <- simulate_dsp_data(scenario = "equal_audpc", return_truth = TRUE,
#'                          seed = 123)
#' sim$truth_metrics
#' sim$diagnostics$calibration
#'
#' # Same AUDPC and same final severity
#' sim_f <- simulate_dsp_data(scenario = "equal_audpc", equal_final = TRUE,
#'                            return_truth = TRUE, noise_sd = 0)
#' sim_f$truth_metrics[, c("treatment", "audpc", "final_severity", "centroid")]
#'
#' # One application at day 20
#' sa <- simulate_dsp_data(scenario = "single_application",
#'                         application_times = 20, times = seq(0, 80, by = 4),
#'                         n_rep = 4, noise_sd = 2, return_truth = TRUE)
#' sa$truth_metrics
#'
#' # A spray programme with irregular assessments
#' ma <- simulate_dsp_data(scenario = "multiple_applications",
#'                         application_times = c(0, 14, 28, 42, 56, 70, 84, 98),
#'                         times = c(seq(0, 98, by = 14), 105, 112, 119),
#'                         n_rep = 4, noise_sd = 2, return_truth = TRUE)
#' ma$truth_metrics
#'
#' \donttest{
#' # Estimated versus true descriptors
#' fsp <- functional_suppression_profiles(
#'   data = sim$data, reference = "Control", time = "time",
#'   response = "severity", treatment = "treatment", threshold = 5, k = 3
#' )
#' merge(fsp$summary[, c("treatment", "protected_area", "centroid")],
#'       sim$truth_metrics[, c("treatment", "protected_area", "centroid")],
#'       by = "treatment", suffixes = c("_est", "_true"))
#' }
#' @export
simulate_dsp_data <- function(
    seed = 123,
    scenario = c("legacy", "equal_audpc", "single_application",
                 "multiple_applications"),
    times = NULL,
    n_rep = 4,
    control_model = "logistic",
    control_params = list(),
    application_times = NULL,
    profiles = NULL,
    target_control = 0.5,
    equal_final = FALSE,
    final_severity = NULL,
    noise_sd = 2,
    block_sd = 0,
    rho = 0,
    threshold = 5,
    monotonic = TRUE,
    return_truth = FALSE,
    time_domain = NULL,
    grid_size = 2001
) {
  scenario <- match.arg(scenario)
  supplied <- names(match.call())[-1]
  if (is.null(times)) times <- .sim_default_times(scenario)
  .sim_check_times(times)
  times <- sort(times)
  .sim_check_scalar(n_rep, "n_rep", lower = 1, integer = TRUE)
  .sim_check_scalar(noise_sd, "noise_sd", lower = 0)
  .sim_check_scalar(block_sd, "block_sd", lower = 0)
  .sim_check_scalar(threshold, "threshold", lower = 0)
  if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) || rho < 0 || rho >= 1) {
    stop("`rho` must be a single number with 0 <= rho < 1.", call. = FALSE)
  }
  if (!is.logical(monotonic) || length(monotonic) != 1L || is.na(monotonic)) {
    stop("`monotonic` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(return_truth) || length(return_truth) != 1L || is.na(return_truth)) {
    stop("`return_truth` must be TRUE or FALSE.", call. = FALSE)
  }

  if (scenario == "legacy") {
    not_used <- c("control_model", "control_params", "application_times",
                  "profiles", "target_control", "equal_final", "final_severity",
                  "block_sd", "rho", "monotonic", "time_domain")
    given <- intersect(supplied, not_used)
    if (length(given) > 0) {
      warning("Arguments not used by scenario = \"legacy\": ",
              paste(given, collapse = ", "), ".", call. = FALSE)
    }
    dat <- .with_seed(seed, simulate_dsp_data_internal(times = times, n_rep = n_rep,
                                                       noise_sd = noise_sd))
    if (!return_truth) return(dat)
    return(.sim_legacy_truth(dat, times, n_rep, noise_sd, threshold, grid_size, seed))
  }

  .with_seed(seed, .sim_dsp_scenario(
    scenario = scenario, times = times, n_rep = as.integer(n_rep),
    control_model = control_model, control_params = control_params,
    application_times = application_times, profiles = profiles,
    target_control = target_control, equal_final = equal_final,
    final_severity = final_severity, noise_sd = noise_sd, block_sd = block_sd,
    rho = rho, threshold = threshold, monotonic = monotonic,
    return_truth = return_truth, time_domain = time_domain,
    grid_size = grid_size, seed = seed, supplied = supplied
  ))
}

# Original simulator, kept unchanged so that simulate_dsp_data(seed = 123)
# reproduces the original dataset. `times`, `n_rep` and `noise_sd` default to
# the original values.
simulate_dsp_data_internal <- function(times = seq(0, 60, by = 5), n_rep = 4,
                                       noise_sd = 2) {

  time_seq <- times

  control_curve <- function(t) {
    78 / (1 + exp(-0.13 * (t - 35)))
  }

  dsp_fun <- function(t, profile) {
    dplyr::case_when(
      profile == "Early suppression" ~
        156.7 * exp(-((t - 30)^2) / (2 * 12^2)),

      profile == "Late suppression" ~
        78.9 * exp(-((t - 58)^2) / (2 * 15^2)),

      profile == "Persistent suppression" ~
        43.9 * stats::plogis((t - 20) / 3) * (1 - stats::plogis((t - 65) / 5)),

      profile == "Control" ~ 0
    )
  }

  treatments <- tibble::tibble(
    treatment = c(
      "Control",
      "Early suppression",
      "Persistent suppression",
      "Late suppression"
    ),
    profile = c(
      "Control",
      "Early suppression",
      "Persistent suppression",
      "Late suppression"
    )
  )

  dat_concept <- tidyr::expand_grid(
    treatment = treatments$treatment,
    rep = seq_len(n_rep),
    time = time_seq
  ) |>
    dplyr::left_join(treatments, by = "treatment") |>
    dplyr::mutate(
      y_control = control_curve(.data$time),
      dsp_true = dsp_fun(.data$time, .data$profile),
      severity_true = pmax(0, .data$y_control - .data$dsp_true)
    ) |>
    dplyr::group_by(.data$treatment, .data$rep) |>
    dplyr::mutate(
      severity_true = cummax(.data$severity_true),
      severity = pmin(100, pmax(0, .data$severity_true + stats::rnorm(dplyr::n(), 0, noise_sd)))
    ) |>
    dplyr::ungroup() |>
    dplyr::select(-"profile")

  return(dat_concept)
}

# ---------------------------------------------------------------------------
# Internal helpers for simulate_dsp_data()
# ---------------------------------------------------------------------------

.sim_tol <- 1e-8
.sim_max_amplitude <- 20

.sim_default_times <- function(scenario) {
  switch(scenario,
         legacy = seq(0, 60, by = 5),
         equal_audpc = seq(0, 60, by = 5),
         single_application = seq(0, 80, by = 4),
         multiple_applications = c(seq(0, 98, by = 14), 105, 112, 119))
}

.sim_check_times <- function(times) {
  if (!is.numeric(times) || length(times) < 2L || any(!is.finite(times))) {
    stop("`times` must be a numeric vector of at least two finite values.", call. = FALSE)
  }
  if (anyDuplicated(times)) {
    stop("`times` must not contain duplicated values.", call. = FALSE)
  }
  invisible(TRUE)
}

.sim_check_scalar <- function(x, name, lower = -Inf, upper = Inf, integer = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) && x >= lower && x <= upper
  if (ok && integer) ok <- abs(x - round(x)) < 1e-12
  if (!ok) {
    stop(sprintf("`%s` must be a single %s >= %s.", name,
                 if (integer) "integer" else "number", format(lower)), call. = FALSE)
  }
  invisible(TRUE)
}

# Untreated control as a function of time, with resolved parameters
.sim_control <- function(control_model, control_params, t0, t1) {
  span <- t1 - t0
  if (is.function(control_model)) {
    f <- function(t) {
      y <- control_model(t)
      if (!is.numeric(y) || length(y) != length(t)) {
        stop("`control_model` must return one numeric value per time.", call. = FALSE)
      }
      y
    }
    return(list(fun = f, model = "user", params = list()))
  }
  if (!is.character(control_model) || length(control_model) != 1L ||
      !control_model %in% c("logistic", "gompertz")) {
    stop("`control_model` must be \"logistic\", \"gompertz\" or a function.", call. = FALSE)
  }
  if (!is.list(control_params)) stop("`control_params` must be a list.", call. = FALSE)
  unknown <- setdiff(names(control_params), c("K", "r", "t50"))
  if (length(unknown) > 0) {
    stop("Unknown `control_params`: ", paste(unknown, collapse = ", "),
         ". Use K, r and t50.", call. = FALSE)
  }
  defaults <- list(
    K = 78,
    r = if (control_model == "logistic") 0.13 * 60 / span else 0.10 * 60 / span,
    t50 = t0 + 35 * span / 60
  )
  p <- utils::modifyList(defaults, control_params)
  if (!is.numeric(p$K) || length(p$K) != 1L || !is.finite(p$K) || p$K <= 0 || p$K > 100) {
    stop("`control_params$K` must be in (0, 100].", call. = FALSE)
  }
  if (!is.numeric(p$r) || length(p$r) != 1L || !is.finite(p$r) || p$r <= 0) {
    stop("`control_params$r` must be a positive number.", call. = FALSE)
  }
  if (!is.numeric(p$t50) || length(p$t50) != 1L || !is.finite(p$t50)) {
    stop("`control_params$t50` must be a finite number.", call. = FALSE)
  }
  f <- if (control_model == "logistic") {
    function(t) p$K / (1 + exp(-p$r * (t - p$t50)))
  } else {
    function(t) p$K * exp(-exp(-p$r * (t - p$t50)))
  }
  list(fun = f, model = control_model, params = p)
}

# Cumulative trapezoidal integral
.sim_cumtrapz <- function(x, y) {
  c(0, cumsum(diff(x) * (utils::head(y, -1) + utils::tail(y, -1)) / 2))
}

# Flat-topped bump with maximum 1
.sim_bump <- function(t, p) {
  out <- rep(1, length(t))
  lo <- t < p$start
  hi <- t > p$end
  out[lo] <- exp(-(t[lo] - p$start)^2 / (2 * p$sd_left^2))
  out[hi] <- exp(-(t[hi] - p$end)^2 / (2 * p$sd_right^2))
  out
}

# Realized treated curve from a requested DSP
.sim_realize <- function(yc, dsp_req, monotonic) {
  y <- pmin(yc, pmax(0, yc - dsp_req))
  if (monotonic) y <- pmin(yc, cummax(y))
  y
}

.sim_default_equal_profiles <- function(t0, span) {
  list(
    "Early suppression" = list(start = t0 + 0.5 * span, end = t0 + 0.5 * span,
                               sd_left = 8 / 60 * span, sd_right = 6 / 60 * span),
    "Persistent suppression" = list(start = t0 + 22 / 60 * span, end = t0 + 57 / 60 * span,
                                    sd_left = 6 / 60 * span, sd_right = 8 / 60 * span),
    "Late suppression" = list(start = t0 + 50 / 60 * span, end = t0 + 50 / 60 * span,
                              sd_left = 12 / 60 * span, sd_right = 10 / 60 * span)
  )
}

.sim_check_equal_profiles <- function(profiles) {
  if (!is.list(profiles) || length(profiles) < 1L || is.null(names(profiles)) ||
      any(names(profiles) == "") || anyDuplicated(names(profiles))) {
    stop("`profiles` must be a named list with unique treatment names.", call. = FALSE)
  }
  if ("Control" %in% names(profiles)) {
    stop("\"Control\" is reserved for the untreated reference.", call. = FALSE)
  }
  for (nm in names(profiles)) {
    p <- profiles[[nm]]
    need <- c("start", "end", "sd_left", "sd_right")
    if (!is.list(p) || !all(need %in% names(p))) {
      stop(sprintf("Profile '%s' must be a list with %s.", nm,
                   paste(need, collapse = ", ")), call. = FALSE)
    }
    v <- unlist(p[need])
    if (!is.numeric(v) || any(!is.finite(v)) || p$end < p$start ||
        p$sd_left <= 0 || p$sd_right <= 0) {
      stop(sprintf("Profile '%s': start <= end and positive sd_left and sd_right are required.", nm),
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Calibrate the amplitude A so that the realized protected area equals target.
.sim_calibrate_amplitude <- function(tt, yc, g, target_area, monotonic) {
  area <- function(A) trapz_vec_internal(tt, yc - .sim_realize(yc, A * g, monotonic))
  # The requested peak is capped at .sim_max_amplitude times the maximum
  # control severity: beyond that the realized profile is shaped by the far
  # tails of g rather than by its bump, and no longer has the requested shape.
  A_hi <- .sim_max_amplitude * max(yc) / max(max(g), 1e-300)
  max_area <- area(A_hi)
  if (max_area < target_area) {
    return(list(feasible = FALSE, max_area = max_area))
  }
  f <- function(lA) area(exp(lA)) - target_area
  lo <- log(A_hi) - 60
  ur <- stats::uniroot(f, c(lo, log(A_hi)), tol = 1e-14, maxiter = 500)
  A <- exp(ur$root)
  list(feasible = TRUE, A = A, area = area(A), iter = ur$iter,
       converged = is.finite(ur$estim.prec), max_area = max_area)
}

# Intervention effect of one application, time since application s
.sim_app_effect <- function(s, p) {
  e <- numeric(length(s))
  d <- p$delay; o <- p$onset; D <- p$duration
  ramp <- s >= d & s < d + o
  plat <- s >= d + o & s < d + o + D
  tail_ <- s >= d + o + D
  if (o > 0) e[ramp] <- p$magnitude * (s[ramp] - d) / o
  e[plat] <- p$magnitude
  e[tail_] <- p$magnitude * exp(-p$decay * (s[tail_] - d - o - D))
  e
}

.sim_efficacy <- function(t, p, apps) {
  surv <- rep(1, length(t))
  for (a in apps) surv <- surv * (1 - .sim_app_effect(t - a, p))
  1 - surv
}

.sim_default_intervention_profiles <- function() {
  list(
    "Strong short-lived" = list(magnitude = 0.95, delay = 0, onset = 2, duration = 4, decay = 0.35),
    "Moderate persistent" = list(magnitude = 0.55, delay = 0, onset = 2, duration = 21, decay = 0.04),
    "Delayed" = list(magnitude = 0.80, delay = 10, onset = 2, duration = 7, decay = 0.15),
    "Weak" = list(magnitude = 0.30, delay = 0, onset = 2, duration = 5, decay = 0.15)
  )
}

.sim_check_intervention_profiles <- function(profiles, application_times, t0, t1) {
  if (!is.list(profiles) || length(profiles) < 1L || is.null(names(profiles)) ||
      any(names(profiles) == "") || anyDuplicated(names(profiles))) {
    stop("`profiles` must be a named list with unique treatment names.", call. = FALSE)
  }
  if ("Control" %in% names(profiles)) {
    stop("\"Control\" is reserved for the untreated reference.", call. = FALSE)
  }
  defaults <- list(delay = 0, onset = 2, duration = 7, decay = 0.1)
  out <- list()
  for (nm in names(profiles)) {
    p <- profiles[[nm]]
    if (!is.list(p) || is.null(p$magnitude)) {
      stop(sprintf("Profile '%s' must be a list with at least `magnitude`.", nm), call. = FALSE)
    }
    unknown <- setdiff(names(p), c("magnitude", names(defaults), "application_times"))
    if (length(unknown) > 0) {
      stop(sprintf("Profile '%s' has unknown elements: %s.", nm,
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    p <- utils::modifyList(defaults, p)
    for (el in c("magnitude", "delay", "onset", "duration", "decay")) {
      v <- p[[el]]
      if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0) {
        stop(sprintf("Profile '%s': `%s` must be a single non-negative number.", nm, el),
             call. = FALSE)
      }
    }
    if (p$magnitude > 1) {
      stop(sprintf("Profile '%s': `magnitude` is a proportion and must be in [0, 1].", nm),
           call. = FALSE)
    }
    apps <- if (!is.null(p$application_times)) p$application_times else application_times
    .sim_check_apps(apps, t0, t1, where = sprintf("profile '%s'", nm))
    p$application_times <- sort(apps)
    out[[nm]] <- p
  }
  out
}

.sim_check_apps <- function(apps, t0, t1, where = "`application_times`") {
  if (!is.numeric(apps) || length(apps) < 1L || any(!is.finite(apps))) {
    stop(sprintf("Application times of %s must be finite numbers.", where), call. = FALSE)
  }
  if (anyDuplicated(apps)) {
    stop(sprintf("Application times of %s must not be duplicated.", where), call. = FALSE)
  }
  if (any(apps < t0 | apps > t1)) {
    stop(sprintf("Application times of %s must lie within the time domain [%s, %s].",
                 where, format(t0), format(t1)), call. = FALSE)
  }
  invisible(TRUE)
}

# Descriptors of true curves, with the definitions of functional_summary()
.sim_truth_metrics <- function(curves, threshold, control_label = "Control") {
  trts <- unique(curves$treatment)
  summ <- functional_summary(
    curves[, c("treatment", "time", "dsp_true")],
    time = "time", response = "dsp_true", treatment = "treatment",
    threshold = threshold
  )
  summ <- summ[match(trts, summ$treatment), , drop = FALSE]
  audpc <- vapply(trts, function(tr) {
    d <- curves[curves$treatment == tr, ]
    trapz_vec_internal(d$time, d$severity_true)
  }, numeric(1))
  final <- vapply(trts, function(tr) {
    d <- curves[curves$treatment == tr, ]
    d$severity_true[which.max(d$time)]
  }, numeric(1))
  audpc_c <- audpc[trts == control_label]
  no_supp <- !(summ$max_suppression > 0)
  tibble::tibble(
    treatment = trts,
    final_severity = unname(final),
    audpc = unname(audpc),
    relative_control = unname(1 - audpc / audpc_c),
    protected_area = summ$protected_area,
    max_suppression = summ$max_suppression,
    time_max_suppression = ifelse(no_supp, NA_real_, summ$time_max_suppression),
    persistence = summ$persistence,
    centroid = ifelse(no_supp, NA_real_, summ$centroid)
  )
}

# Observation model: block effects + AR(1) plot errors, truncated to 0-100
.sim_observe <- function(truth_obs, trts, times, n_rep, noise_sd, block_sd, rho) {
  n_t <- length(times)
  n_plot <- length(trts) * n_rep
  u <- stats::rnorm(n_rep) * block_sd
  z <- matrix(stats::rnorm(n_plot * n_t), nrow = n_t)
  phi <- rho^diff(times)
  eps <- z
  if (n_t > 1) {
    for (i in 2:n_t) {
      eps[i, ] <- phi[i - 1] * eps[i - 1, ] + sqrt(1 - phi[i - 1]^2) * z[i, ]
    }
  }
  eps <- eps * noise_sd
  grid <- tidyr::expand_grid(treatment = trts, rep = seq_len(n_rep), time = times)
  grid$plot_id <- paste0(grid$treatment, "_r", grid$rep)
  dat <- dplyr::left_join(grid, truth_obs, by = c("treatment", "time"))
  # plots in the order of `grid` (treatment, then rep); times within plot
  dat$severity <- pmin(100, pmax(0, dat$severity_true + u[dat$rep] + as.vector(eps)))
  dat[, c("treatment", "rep", "plot_id", "time", "y_control", "dsp_requested",
          "dsp_true", "severity_true", "severity")]
}

.sim_checks <- function(curves, monotonic, n_times, n_apps, grid_size, converged,
                        control_label = "Control") {
  trts <- unique(curves$treatment)
  viol <- max(0,
              -curves$y_control, curves$y_control - 100,
              -curves$severity_true, curves$severity_true - curves$y_control,
              -curves$dsp_true, curves$dsp_true - curves$y_control)
  ident <- max(abs(curves$severity_true + curves$dsp_true - curves$y_control))
  min_incr <- min(vapply(trts, function(tr) {
    d <- curves[curves$treatment == tr, ]
    min(diff(d$severity_true[order(d$time)]))
  }, numeric(1)))
  audpc <- vapply(trts[trts != control_label], function(tr) {
    d <- curves[curves$treatment == tr, ]
    trapz_vec_internal(d$time, d$severity_true)
  }, numeric(1))
  final <- vapply(trts[trts != control_label], function(tr) {
    d <- curves[curves$treatment == tr, ]
    d$severity_true[which.max(d$time)]
  }, numeric(1))
  tibble::tibble(
    max_bound_violation = viol,
    max_identity_error = ident,
    monotonic_requested = monotonic,
    min_true_increment = min_incr,
    true_curves_monotonic = min_incr >= -1e-10,
    audpc_range = if (length(audpc)) diff(range(audpc)) else NA_real_,
    audpc_max_rel_diff = if (length(audpc)) diff(range(audpc)) / mean(audpc) else NA_real_,
    final_range = if (length(final)) diff(range(final)) else NA_real_,
    n_times = n_times,
    n_applications = n_apps,
    grid_size = grid_size,
    tolerance = .sim_tol,
    converged = converged
  )
}

# Main driver for the new scenarios
.sim_dsp_scenario <- function(scenario, times, n_rep, control_model, control_params,
                              application_times, profiles, target_control,
                              equal_final, final_severity, noise_sd, block_sd, rho,
                              threshold, monotonic, return_truth, time_domain,
                              grid_size, seed, supplied = character()) {
  if (is.null(time_domain)) time_domain <- range(times)
  if (!is.numeric(time_domain) || length(time_domain) != 2L ||
      any(!is.finite(time_domain)) || time_domain[2] <= time_domain[1]) {
    stop("`time_domain` must be two increasing finite numbers.", call. = FALSE)
  }
  t0 <- time_domain[1]; t1 <- time_domain[2]; span <- t1 - t0
  if (any(times < t0 - 1e-12 | times > t1 + 1e-12)) {
    stop("`times` must lie within `time_domain`.", call. = FALSE)
  }
  .sim_check_scalar(grid_size, "grid_size", lower = 1001, integer = TRUE)
  ctrl <- .sim_control(control_model, control_params, t0, t1)
  base_grid <- seq(t0, t1, length.out = grid_size)

  if (scenario == "equal_audpc") {
    if (!is.numeric(target_control) || length(target_control) != 1L ||
        !is.finite(target_control) || target_control <= 0 || target_control >= 1) {
      stop("`target_control` must be a proportion strictly between 0 and 1.", call. = FALSE)
    }
    if (!is.logical(equal_final) || length(equal_final) != 1L || is.na(equal_final)) {
      stop("`equal_final` must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(application_times)) {
      warning("`application_times` is not used by scenario = \"equal_audpc\".", call. = FALSE)
    }
    default_profiles <- is.null(profiles)
    if (default_profiles) profiles <- .sim_default_equal_profiles(t0, span)
    .sim_check_equal_profiles(profiles)
    landmarks <- unlist(lapply(profiles, function(p) c(p$start, p$end)))
    tt <- sort(unique(c(base_grid, landmarks[landmarks > t0 & landmarks < t1])))
    yc <- ctrl$fun(tt)
    .sim_check_control(yc, monotonic)
    audpc_c <- trapz_vec_internal(tt, yc)
    target_area <- target_control * audpc_c
    cal <- .sim_calibrate_equal(tt, yc, profiles, target_area, monotonic,
                                equal_final, final_severity, t0, span)
    profiles <- cal$profiles
    eval_curves <- function(tg) {
      ycg <- ctrl$fun(tg)
      out <- list(tibble::tibble(treatment = "Control", time = tg, y_control = ycg,
                                 dsp_requested = 0, dsp_true = 0, severity_true = ycg))
      for (nm in names(profiles)) {
        p <- profiles[[nm]]
        req <- p$amplitude * .sim_bump(tg, p)
        sev <- .sim_realize(ycg, req, monotonic)
        out[[nm]] <- tibble::tibble(treatment = nm, time = tg, y_control = ycg,
                                    dsp_requested = req, dsp_true = ycg - sev,
                                    severity_true = sev)
      }
      dplyr::bind_rows(out)
    }
    n_apps <- 0L
    calib_tab <- cal$table
    converged <- all(calib_tab$converged)
  } else {
    if (any(c("target_control", "equal_final", "final_severity") %in% supplied)) {
      warning("`target_control`, `equal_final` and `final_severity` are used only by ",
              "scenario = \"equal_audpc\".", call. = FALSE)
    }
    if (is.null(application_times)) {
      application_times <- if (scenario == "single_application") {
        t0 + 0.25 * span
      } else {
        seq(t0, t0 + 0.85 * span, by = 14)
      }
    }
    .sim_check_apps(application_times, t0, t1)
    if (scenario == "single_application" && length(application_times) != 1L &&
        is.null(profiles)) {
      stop("scenario = \"single_application\" takes one application time; ",
           "use \"multiple_applications\" for more.", call. = FALSE)
    }
    if (is.null(profiles)) profiles <- .sim_default_intervention_profiles()
    profiles <- .sim_check_intervention_profiles(profiles, application_times, t0, t1)
    landmarks <- unlist(lapply(profiles, function(p) {
      a <- p$application_times
      c(a, a + p$delay, a + p$delay + p$onset, a + p$delay + p$onset + p$duration)
    }))
    tt <- sort(unique(c(base_grid, landmarks[landmarks > t0 & landmarks < t1])))
    yc <- ctrl$fun(tt)
    .sim_check_control(yc, monotonic)
    if (any(diff(yc) < -1e-12)) {
      stop("The intervention scenarios need a non-decreasing control curve.", call. = FALSE)
    }
    eval_curves <- function(tg) {
      ycg <- ctrl$fun(tg)
      out <- list(tibble::tibble(treatment = "Control", time = tg, y_control = ycg,
                                 dsp_requested = 0, dsp_true = 0, severity_true = ycg,
                                 efficacy = 0))
      for (nm in names(profiles)) {
        p <- profiles[[nm]]
        E <- .sim_efficacy(tg, p, p$application_times)
        tau <- tg - .sim_cumtrapz(tg, E)
        sev <- pmin(ycg, ctrl$fun(tau))
        out[[nm]] <- tibble::tibble(treatment = nm, time = tg, y_control = ycg,
                                    dsp_requested = ycg - sev, dsp_true = ycg - sev,
                                    severity_true = sev, efficacy = E)
      }
      dplyr::bind_rows(out)
    }
    n_apps <- vapply(profiles, function(p) length(p$application_times), integer(1))
    calib_tab <- NULL
    converged <- TRUE
  }

  trts <- c("Control", names(profiles))
  dense <- eval_curves(tt)
  # Noise-free curves at the assessment times, evaluated on the dense grid plus
  # the assessment times so that the running maximum and the slowed clock are
  # computed as on the dense grid.
  tg_obs <- sort(unique(c(tt, times)))
  at_obs <- eval_curves(tg_obs)
  at_obs <- at_obs[at_obs$time %in% times, , drop = FALSE]
  obs_truth <- at_obs[, c("treatment", "time", "y_control", "dsp_requested",
                          "dsp_true", "severity_true")]
  dat <- .sim_observe(obs_truth, trts, times, n_rep, noise_sd, block_sd, rho)

  if (!return_truth) return(dat)

  truth_metrics <- .sim_truth_metrics(dense, threshold)
  sampled_truth_metrics <- .sim_truth_metrics(at_obs, threshold)

  calibration <- .sim_calibration_table(
    calib_tab, truth_metrics,
    if (scenario == "equal_audpc") target_control else NA_real_)
  checks <- .sim_checks(dense, monotonic, length(times),
                        if (length(n_apps) == 1L) n_apps else max(n_apps),
                        length(tt), converged)
  if (scenario != "equal_audpc") checks$n_applications_by_treatment <- list(n_apps)

  if (scenario == "equal_audpc" && default_profiles) .sim_check_labels(truth_metrics)

  res <- list(
    data = dat,
    truth_curves = dense,
    truth_metrics = truth_metrics,
    sampled_truth_metrics = sampled_truth_metrics,
    parameters = list(
      scenario = scenario, seed = seed, times = times, time_domain = time_domain,
      n_rep = n_rep, control_model = ctrl$model, control_params = ctrl$params,
      application_times = if (scenario == "equal_audpc") NULL else application_times,
      profiles = profiles,
      target_control = if (scenario == "equal_audpc") target_control else NULL,
      equal_final = if (scenario == "equal_audpc") equal_final else NULL,
      final_severity = if (scenario == "equal_audpc") cal$final_target else NULL,
      noise_sd = noise_sd, block_sd = block_sd, rho = rho, threshold = threshold,
      monotonic = monotonic, grid_size = grid_size, n_dense = length(tt)
    ),
    diagnostics = list(calibration = calibration, checks = checks)
  )
  class(res) <- c("simulate_dsp", "list")
  res
}

.sim_check_control <- function(yc, monotonic) {
  if (any(!is.finite(yc)) || any(yc < 0) || any(yc > 100)) {
    stop("The control curve must be finite and within 0-100 over the time domain.",
         call. = FALSE)
  }
  if (monotonic && any(diff(yc) < -1e-12)) {
    stop("`monotonic = TRUE` needs a non-decreasing control curve.", call. = FALSE)
  }
  invisible(TRUE)
}

# Calibrate all equal-AUDPC profiles (amplitude, and sd_right for equal_final)
.sim_calibrate_equal <- function(tt, yc, profiles, target_area, monotonic,
                                 equal_final, final_severity, t0, span) {
  n <- length(tt)
  one <- function(p) {
    g <- .sim_bump(tt, p)
    cal <- .sim_calibrate_amplitude(tt, yc, g, target_area, monotonic)
    if (!cal$feasible) return(c(cal, final = NA_real_))
    sev <- .sim_realize(yc, cal$A * g, monotonic)
    c(cal, final = sev[n])
  }
  final_target <- NULL
  if (equal_final) {
    sr_grid <- exp(seq(log(span / 300), log(span * 5), length.out = 80))
    scans <- lapply(profiles, function(p) {
      vapply(sr_grid, function(s) { p$sd_right <- s; one(p)$final }, numeric(1))
    })
    ranges <- vapply(scans, function(v) {
      if (all(is.na(v))) c(NA_real_, NA_real_) else range(v, na.rm = TRUE)
    }, numeric(2))
    if (any(is.na(ranges))) {
      bad <- names(profiles)[is.na(ranges[1, ])]
      stop("Equal AUDPC is infeasible for profile(s) ", paste(bad, collapse = ", "),
           " at target_control = ", format(target_area), " protected area.", call. = FALSE)
    }
    lo <- max(ranges[1, ]); hi <- min(ranges[2, ])
    if (lo >= hi) {
      stop(sprintf(paste0("No common final severity is attainable by all profiles with ",
                          "equal AUDPC (attainable intervals do not overlap: %s)."),
                   paste(sprintf("%s [%.2f, %.2f]", names(profiles), ranges[1, ], ranges[2, ]),
                         collapse = "; ")), call. = FALSE)
    }
    final_target <- if (is.null(final_severity)) (lo + hi) / 2 else final_severity
    if (!is.numeric(final_target) || length(final_target) != 1L ||
        final_target <= lo || final_target >= hi) {
      stop(sprintf(paste0("`final_severity` = %s is not attainable by all profiles with ",
                          "equal AUDPC; choose a value in (%.4f, %.4f)."),
                   format(final_severity), lo, hi), call. = FALSE)
    }
    for (nm in names(profiles)) {
      v <- scans[[nm]] - final_target
      ok <- which(!is.na(v[-length(v)]) & !is.na(v[-1]) &
                    sign(v[-length(v)]) != sign(v[-1]))
      if (length(ok) == 0) {
        stop(sprintf("Profile '%s' cannot reach final severity %.4f.", nm, final_target),
             call. = FALSE)
      }
      i <- ok[1]
      p <- profiles[[nm]]
      f <- function(ls) { p$sd_right <- exp(ls); one(p)$final - final_target }
      ur <- stats::uniroot(f, log(sr_grid[c(i, i + 1)]), tol = 1e-14, maxiter = 500)
      profiles[[nm]]$sd_right <- exp(ur$root)
      profiles[[nm]]$final_iter <- ur$iter
    }
  }
  rows <- list()
  for (nm in names(profiles)) {
    cal <- one(profiles[[nm]])
    if (!cal$feasible) {
      stop(sprintf(paste0("target_control = %.4f is infeasible for profile '%s': the largest ",
                          "attainable relative control with this shape is %.4f. Lower ",
                          "`target_control` or change the profile shape."),
                   target_area / trapz_vec_internal(tt, yc), nm,
                   cal$max_area / trapz_vec_internal(tt, yc)), call. = FALSE)
    }
    rel_err <- abs(cal$area - target_area) / target_area
    if (rel_err > .sim_tol) {
      stop(sprintf("Calibration of profile '%s' did not reach the tolerance (relative error %.3g).",
                   nm, rel_err), call. = FALSE)
    }
    if (!is.null(final_target) && abs(cal$final - final_target) > .sim_tol) {
      stop(sprintf("Final severity of profile '%s' is %.6f, not %.6f within tolerance.",
                   nm, cal$final, final_target), call. = FALSE)
    }
    profiles[[nm]]$amplitude <- cal$A
    rows[[nm]] <- tibble::tibble(
      treatment = nm, amplitude = cal$A, iterations = cal$iter,
      converged = isTRUE(cal$converged) && rel_err <= .sim_tol,
      final_target = if (is.null(final_target)) NA_real_ else final_target
    )
  }
  list(profiles = profiles, table = dplyr::bind_rows(rows), final_target = final_target)
}

.sim_calibration_table <- function(calib_tab, truth_metrics, target_control = NA_real_) {
  ctrl <- truth_metrics[truth_metrics$treatment == "Control", ]
  tm <- truth_metrics[truth_metrics$treatment != "Control", ]
  if (is.null(calib_tab)) {
    calib_tab <- tibble::tibble(treatment = tm$treatment, amplitude = NA_real_,
                                iterations = NA_integer_, converged = NA,
                                final_target = NA_real_)
  }
  tab <- dplyr::left_join(tm[, c("treatment", "audpc", "relative_control", "final_severity")],
                          calib_tab, by = "treatment")
  target_audpc <- (1 - target_control) * ctrl$audpc
  tibble::tibble(
    treatment = tab$treatment,
    target_audpc = target_audpc,
    realized_audpc = tab$audpc,
    abs_error = abs(tab$audpc - target_audpc),
    rel_error = abs(tab$audpc - target_audpc) / target_audpc,
    target_control = target_control,
    realized_control = tab$relative_control,
    final_severity = tab$final_severity,
    final_target = tab$final_target,
    final_abs_error = abs(tab$final_severity - tab$final_target),
    amplitude = tab$amplitude,
    converged = tab$converged,
    iterations = as.integer(tab$iterations)
  )
}

.sim_check_labels <- function(tm) {
  g <- function(nm, col) tm[[col]][tm$treatment == nm]
  cen <- c(g("Early suppression", "centroid"), g("Persistent suppression", "centroid"),
           g("Late suppression", "centroid"))
  per <- c(g("Early suppression", "persistence"), g("Persistent suppression", "persistence"),
           g("Late suppression", "persistence"))
  per_bad <- max(per) > 0 && (which.max(per) != 2 || sum(per == max(per)) > 1)
  if (length(cen) == 3 && (anyNA(cen) || is.unsorted(cen, strictly = TRUE) || per_bad)) {
    warning("The realized descriptors do not match the default profile labels ",
            "(centroid early < persistent < late, longest persistence for the persistent ",
            "profile); check `truth_metrics`.", call. = FALSE)
  }
  invisible(TRUE)
}

.sim_legacy_truth <- function(dat, times, n_rep, noise_sd, threshold, grid_size, seed) {
  .sim_check_scalar(grid_size, "grid_size", lower = 1001, integer = TRUE)
  t0 <- min(times); t1 <- max(times)
  tt <- seq(t0, t1, length.out = grid_size)
  control_curve <- function(t) 78 / (1 + exp(-0.13 * (t - 35)))
  req <- list(
    "Early suppression" = function(t) 156.7 * exp(-((t - 30)^2) / (2 * 12^2)),
    "Persistent suppression" = function(t) 43.9 * stats::plogis((t - 20) / 3) *
      (1 - stats::plogis((t - 65) / 5)),
    "Late suppression" = function(t) 78.9 * exp(-((t - 58)^2) / (2 * 15^2))
  )
  mk <- function(tg) {
    ycg <- control_curve(tg)
    out <- list(tibble::tibble(treatment = "Control", time = tg, y_control = ycg,
                               dsp_requested = 0, dsp_true = 0, severity_true = ycg))
    for (nm in names(req)) {
      r <- req[[nm]](tg)
      sev <- cummax(pmax(0, ycg - r))
      out[[nm]] <- tibble::tibble(treatment = nm, time = tg, y_control = ycg,
                                  dsp_requested = r, dsp_true = ycg - sev,
                                  severity_true = sev)
    }
    dplyr::bind_rows(out)
  }
  dense <- mk(tt)
  # Sampled truth as in the legacy data: constraints applied on the assessment grid
  at_obs <- mk(times)
  tm <- .sim_truth_metrics(dense, threshold)
  stm <- .sim_truth_metrics(at_obs, threshold)
  calibration <- .sim_calibration_table(NULL, tm, 0.70)
  res <- list(
    data = dat,
    truth_curves = dense,
    truth_metrics = tm,
    sampled_truth_metrics = stm,
    parameters = list(scenario = "legacy", seed = seed, times = times, n_rep = n_rep,
                      noise_sd = noise_sd, threshold = threshold, grid_size = grid_size,
                      control_model = "logistic",
                      control_params = list(K = 78, r = 0.13, t50 = 35)),
    diagnostics = list(
      calibration = calibration,
      checks = .sim_checks(dense, TRUE, length(times), 0L, length(tt), NA)
    )
  )
  class(res) <- c("simulate_dsp", "list")
  res
}

#' @export
print.simulate_dsp <- function(x, ...) {
  cat("Simulated Disease Suppression Profile data\n")
  cat("Scenario:", x$parameters$scenario, "\n")
  cat("Treatments:", paste(unique(x$data$treatment), collapse = ", "), "\n")
  cat("Assessments:", length(unique(x$data$time)), " Replicates:", x$parameters$n_rep, "\n\n")
  cat("True functional descriptors (dense grid):\n")
  print(x$truth_metrics, n = Inf, width = Inf)
  invisible(x)
}
