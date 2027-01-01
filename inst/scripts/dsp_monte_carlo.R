# Monte Carlo study of the recovery of functional suppression descriptors.
# Research script, not part of the package API. It is not run during package
# checks, documentation building or CI.
#
# Usage (from R):
#   source(system.file("scripts", "dsp_monte_carlo.R", package = "r4pde"))
#   # quick development run
#   res <- run_dsp_monte_carlo(n_sim = 2, n_assess = c(5, 13), n_rep = 4,
#                              noise_sd = 3, out_dir = "mc_dev")
#   # full study (slow: one GAM fit per simulated experiment, about 1-3 s
#   # each; 45 design cells x 500 replicates is roughly 22,500 fits)
#   res <- run_dsp_monte_carlo(n_sim = 500, out_dir = "mc_full", cores = 4)
#   plot_dsp_mc_error(res$summary)
#
# For every design cell (scenario x number of assessments x replicates x
# measurement error) and simulation replicate, the script simulates data with
# simulate_dsp_data(), analyses them with functional_suppression_profiles(),
# and compares the estimated descriptors with two truths: `dense` (continuous
# latent curves) and `sampled` (noise-free curves at the assessment times).
# The dense-minus-sampled difference is the error due to the assessment
# schedule; the rest is due to noise and estimation.
#
# Two estimators are recorded:
#   * "raw": the descriptors of functional_suppression_profiles()$summary,
#     computed on the observed mean contrast (linear interpolation between
#     assessments);
#   * "smoothed": the same descriptors computed with functional_summary() on
#     the fitted suppression curves (functional_suppression_profiles()$dsp_curves),
#     the curves that the clustering uses.
# Failed fits are recorded with their error message and counted in the failure
# rate; they are never dropped silently.

dsp_descriptors <- c("protected_area", "max_suppression", "persistence", "centroid")

# One simulated experiment -> long table of estimates and truths
dsp_mc_one <- function(scenario, n_assess, n_rep, noise_sd, sim_id, seed,
                       time_domain = c(0, 60), threshold = 5, k = 3, ...) {
  times <- seq(time_domain[1], time_domain[2], length.out = n_assess)
  sim <- r4pde::simulate_dsp_data(scenario = scenario, times = times,
                                  time_domain = time_domain, n_rep = n_rep,
                                  noise_sd = noise_sd, threshold = threshold,
                                  return_truth = TRUE, seed = seed, ...)
  trts <- setdiff(unique(sim$data$treatment), "Control")
  truth <- rbind(
    cbind(truth = "dense", as.data.frame(sim$truth_metrics)),
    cbind(truth = "sampled", as.data.frame(sim$sampled_truth_metrics))
  )
  truth <- truth[truth$treatment %in% trts, ]
  truth_long <- do.call(rbind, lapply(dsp_descriptors, function(d) {
    data.frame(truth = truth$truth, treatment = truth$treatment, descriptor = d,
               true_value = truth[[d]])
  }))

  fit <- tryCatch(
    suppressMessages(suppressWarnings(r4pde::functional_suppression_profiles(
      data = sim$data, reference = "Control", time = "time", response = "severity",
      treatment = "treatment", threshold = threshold, k = k
    ))),
    error = function(e) e
  )
  design <- data.frame(scenario = scenario, n_assess = n_assess, n_rep = n_rep,
                       noise_sd = noise_sd, sim_id = sim_id, seed = seed)
  if (inherits(fit, "error")) {
    est <- expand.grid(estimator = c("raw", "smoothed"), treatment = trts,
                       descriptor = dsp_descriptors, stringsAsFactors = FALSE)
    est$estimate <- NA_real_
    est$failed <- TRUE
    est$message <- conditionMessage(fit)
  } else {
    raw <- as.data.frame(fit$summary)
    curves <- as.data.frame(fit$dsp_curves$curves)
    curves$treatment <- as.character(curves$treatment)
    curves$dsp <- curves$mu * 100  # fitted on the proportion scale
    sm <- as.data.frame(r4pde::functional_summary(curves, time = "time", response = "dsp",
                                                  treatment = "treatment",
                                                  threshold = threshold))
    est <- do.call(rbind, lapply(c("raw", "smoothed"), function(e) {
      x <- if (e == "raw") raw else sm
      do.call(rbind, lapply(dsp_descriptors, function(d) {
        data.frame(estimator = e, treatment = x$treatment, descriptor = d,
                   estimate = x[[d]])
      }))
    }))
    est$failed <- !is.finite(est$estimate)
    est$message <- ifelse(est$failed, "non-finite estimate", NA_character_)
  }
  out <- merge(est, truth_long, by = c("treatment", "descriptor"))
  cbind(design[rep(1, nrow(out)), ], out, row.names = NULL)
}

run_dsp_monte_carlo <- function(n_sim = 500,
                                scenarios = "equal_audpc",
                                n_assess = c(5, 7, 9, 11, 13),
                                n_rep = c(3, 4, 6),
                                noise_sd = c(1, 3, 5),
                                base_seed = 20270101,
                                out_dir = tempdir(),
                                cores = 1,
                                ...) {
  design <- expand.grid(scenario = scenarios, n_assess = n_assess, n_rep = n_rep,
                        noise_sd = noise_sd, sim_id = seq_len(n_sim),
                        stringsAsFactors = FALSE)
  # Reproducible, design-independent seeds: the same sim_id uses the same seed
  # in every design cell (common random numbers across cells).
  design$seed <- base_seed + design$sim_id
  run_row <- function(i) {
    d <- design[i, ]
    dsp_mc_one(d$scenario, d$n_assess, d$n_rep, d$noise_sd, d$sim_id, d$seed, ...)
  }
  rows <- if (cores > 1 && .Platform$OS.type != "windows") {
    parallel::mclapply(seq_len(nrow(design)), run_row, mc.cores = cores)
  } else {
    lapply(seq_len(nrow(design)), run_row)
  }
  results <- do.call(rbind, rows)
  summary <- summarise_dsp_mc(results)

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  params <- list(n_sim = n_sim, scenarios = scenarios, n_assess = n_assess,
                 n_rep = n_rep, noise_sd = noise_sd, base_seed = base_seed,
                 extra = list(...), r4pde_version = as.character(utils::packageVersion("r4pde")),
                 date = Sys.time())
  saveRDS(params, file.path(out_dir, "mc_parameters.rds"))
  utils::write.csv(design, file.path(out_dir, "mc_design.csv"), row.names = FALSE)
  utils::write.csv(results, file.path(out_dir, "mc_results.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(out_dir, "mc_summary.csv"), row.names = FALSE)
  invisible(list(results = results, summary = summary, parameters = params))
}

# Bias, MAE, RMSE and failure rate by scenario, design, estimator, truth,
# treatment and descriptor. Failures count in the denominator of the failure
# rate; error metrics use the successful fits.
summarise_dsp_mc <- function(results) {
  keys <- c("scenario", "n_assess", "n_rep", "noise_sd", "estimator", "truth",
            "treatment", "descriptor")
  sp <- split(results, results[keys], drop = TRUE)
  out <- do.call(rbind, lapply(sp, function(x) {
    ok <- !x$failed & is.finite(x$true_value)
    err <- x$estimate[ok] - x$true_value[ok]
    cbind(x[1, keys],
          n_sim = nrow(x),
          n_failed = sum(x$failed),
          failure_rate = mean(x$failed),
          n_undefined_truth = sum(!is.finite(x$true_value)),
          bias = if (length(err)) mean(err) else NA_real_,
          mae = if (length(err)) mean(abs(err)) else NA_real_,
          rmse = if (length(err)) sqrt(mean(err^2)) else NA_real_,
          row.names = NULL)
  }))
  rownames(out) <- NULL
  out
}

# Estimation error as a function of assessment frequency
plot_dsp_mc_error <- function(summary, metric = c("rmse", "bias", "mae"),
                              estimator = "raw", n_rep = NULL) {
  metric <- match.arg(metric)
  stopifnot(requireNamespace("ggplot2", quietly = TRUE))
  s <- summary[summary$estimator == estimator, ]
  if (!is.null(n_rep)) s <- s[s$n_rep %in% n_rep, ]
  s$noise <- factor(paste0("SD ", s$noise_sd, " pp"), levels = unique(paste0("SD ", sort(s$noise_sd), " pp")))
  s$treatment <- sub(" suppression", "", s$treatment)
  ggplot2::ggplot(s, ggplot2::aes(n_assess, .data[[metric]], colour = treatment,
                                  linetype = truth, shape = truth)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1.5) +
    ggplot2::facet_grid(descriptor ~ noise + n_rep, scales = "free_y",
                        labeller = ggplot2::labeller(n_rep = function(x) paste(x, "reps"))) +
    ggplot2::scale_colour_manual(values = c(Early = "#D55E00", Persistent = "#009E73",
                                            Late = "#0072B2")) +
    ggplot2::labs(x = "Number of assessments", y = toupper(metric),
                  colour = "Profile", linetype = "Truth", shape = "Truth") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_blank())
}
