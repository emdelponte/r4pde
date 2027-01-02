# Suppression curves from a GAM fitted to plot severities, used by
# functional_suppression_profiles(curve_model = "plot").

# Persistence of every column of a matrix of curves, with the threshold
# crossings located by linear interpolation. Same definition as
# time_above_internal(rule = "linear").
.dsp_persistence_cols <- function(t, S, h) {
  n <- nrow(S)
  a <- S[-n, , drop = FALSE]
  b <- S[-1, , drop = FALSE]
  hi <- pmax(a, b)
  lo <- pmin(a, b)
  frac <- ifelse(lo > h, 1, ifelse(hi > h, (hi - h) / (hi - lo), 0))
  colSums(frac * diff(t))
}

.dsp_trapz_cols <- function(t, S) {
  n <- nrow(S)
  colSums(diff(t) * (S[-n, , drop = FALSE] + S[-1, , drop = FALSE]) / 2)
}

# Fit severity ~ treatment + s(time, by = treatment) with random intercepts for
# blocks and plots, and return the suppression curves (reference minus
# treatment) in the structure of functional_curves(). `mu` is stored as a
# proportion for percentage data, as in functional_curves().
.dsp_plot_curves <- function(data, reference, time, response, treatment, block,
                             plot_id, trts, threshold, severity_scale,
                             conf_level = 0.95, n_draws = 1000, seed = 1,
                             k_smooth = 10, grid_n = 140) {
  d <- data.frame(
    treatment = as.character(data[[treatment]]),
    unit = .dsp_unit_id(data, NULL, if (!is.null(plot_id)) plot_id else c(treatment, block)),
    block = if (is.null(block)) "all" else as.character(data[[block]]),
    time = as.numeric(data[[time]]), y = as.numeric(data[[response]]),
    stringsAsFactors = FALSE
  )
  has_block <- !is.null(block)
  d <- d[!is.na(d$treatment) & is.finite(d$time) & is.finite(d$y), , drop = FALSE]
  # rows without a block are left out here as in the plot-level outcomes, which
  # already gave a warning
  d <- d[!is.na(d$block), , drop = FALSE]
  # several observations of a plot at one time are subsamples
  d <- stats::aggregate(y ~ treatment + unit + block + time, data = d, FUN = mean)

  n_unit <- tapply(d$unit, factor(d$treatment, levels = trts), function(u) length(unique(u)))
  n_unit[is.na(n_unit)] <- 0
  if (any(n_unit < 2)) {
    stop("`curve_model = \"plot\"` needs at least two plots per treatment; see: ",
         paste(names(n_unit)[n_unit < 2], collapse = ", "), ".", call. = FALSE)
  }
  n_time <- tapply(d$time, d$treatment, function(x) length(unique(x)))
  if (any(n_time < 4)) {
    stop("`curve_model = \"plot\"` needs at least four assessment times per treatment; see: ",
         paste(names(n_time)[n_time < 4], collapse = ", "), ".", call. = FALSE)
  }

  # curves are compared over the period observed in every treatment
  lim <- c(max(tapply(d$time, d$treatment, min)), min(tapply(d$time, d$treatment, max)))
  if (lim[1] >= lim[2]) {
    stop("The treatments have no common observation period.", call. = FALSE)
  }
  if (lim[1] > min(d$time) || lim[2] < max(d$time)) {
    warning("Treatments were observed over different periods; the fitted suppression curves cover ",
            format(lim[1]), " to ", format(lim[2]), ", the period common to all.", call. = FALSE)
  }

  lev <- c(reference, setdiff(trts, reference))
  d$treatment <- factor(d$treatment, levels = lev)
  d$unit <- factor(d$unit)
  d$block <- factor(d$block)
  has_block <- has_block && nlevels(d$block) > 1
  k_eff <- min(k_smooth, min(n_time))
  terms <- c("treatment", sprintf("s(time, by = treatment, k = %d)", as.integer(k_eff)),
             if (has_block) "s(block, bs = \"re\")", "s(unit, bs = \"re\")")
  form <- stats::as.formula(paste("y ~", paste(terms, collapse = " + ")))
  m <- tryCatch(mgcv::gam(form, data = d, method = "REML"), error = function(e) e)
  if (inherits(m, "error")) {
    stop("The plot-level GAM could not be fitted: ", conditionMessage(m), call. = FALSE)
  }
  if (!isTRUE(m$converged)) {
    warning("The plot-level GAM did not converge; do not rely on the fitted curves.", call. = FALSE)
  }

  grid <- seq(lim[1], lim[2], length.out = grid_n)
  lp <- function(l) {
    mgcv::predict.gam(m, type = "lpmatrix", exclude = c("s(block)", "s(unit)"),
                      newdata = data.frame(time = grid, treatment = factor(l, levels = lev),
                                           block = d$block[1], unit = d$unit[1]))
  }
  beta <- stats::coef(m)
  draws <- .with_seed(seed, mgcv::rmvn(n_draws, beta, stats::vcov(m, unconditional = TRUE)))
  X0 <- lp(reference)
  pr <- c((1 - conf_level) / 2, (1 + conf_level) / 2)
  q <- function(z) unname(stats::quantile(z, pr, na.rm = TRUE))
  scale <- if (identical(severity_scale, "percent")) 100 else 1

  res <- lapply(setdiff(lev, reference), function(l) {
    X <- X0 - lp(l)
    s <- as.numeric(X %*% beta)
    S <- X %*% t(draws)
    band <- apply(S, 1, q)
    area <- .dsp_trapz_cols(grid, S)
    ar <- q(area)
    # the centroid is a ratio: when the area is close to zero in part of the
    # draws it is unstable and its limits can leave the observation window.
    # With a negative area (more disease than in the reference) it is not a
    # mean time of suppression.
    ce <- q(.dsp_trapz_cols(grid, grid * S) / area)
    if (ar[1] <= 0 || ce[1] < lim[1] || ce[2] > lim[2]) {
      ce <- c(NA_real_, NA_real_)
    }
    pe <- q(.dsp_persistence_cols(grid, S, threshold))
    list(
      curve = tibble::tibble(!!treatment := l, !!time := grid, mu = s / scale,
                             mu_lower = band[1, ] / scale, mu_upper = band[2, ] / scale),
      interval = tibble::tibble(
        !!treatment := l,
        protected_area_lower = ar[1], protected_area_upper = ar[2],
        persistence_lower = pe[1], persistence_upper = pe[2],
        centroid_lower = ce[1], centroid_upper = ce[2])
    )
  })
  curves <- dplyr::bind_rows(lapply(res, `[[`, "curve"))
  intervals <- dplyr::bind_rows(lapply(res, `[[`, "interval"))

  # residual spread in the upper and lower thirds of the fitted severities
  r <- stats::residuals(m)
  cut <- stats::quantile(stats::fitted(m), c(1 / 3, 2 / 3))
  sd_low <- stats::sd(r[stats::fitted(m) <= cut[1]])
  sd_high <- stats::sd(r[stats::fitted(m) >= cut[2]])
  spread <- sd_high / sd_low
  if (is.finite(spread) && spread > 1.5) {
    warning(sprintf(paste(
      "The residual SD of the plot-level GAM is %.1f times as large at high as at low severity.",
      "The model assumes constant variance, so the intervals are approximate;",
      "check the residuals of `dsp_curves$gam`."), spread), call. = FALSE)
  }

  names(d)[match(c("treatment", "time", "y"), names(d))] <- c(treatment, time, response)
  scores <- curves |>
    dplyr::group_by(.data[[treatment]]) |>
    dplyr::summarise(mean_mu = mean(.data[["mu"]]), .groups = "drop") |>
    dplyr::arrange(.data[["mean_mu"]])
  plot_mean <- ggplot2::ggplot(curves, ggplot2::aes(
      x = .data[[time]], y = .data[["mu"]], color = .data[[treatment]])) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::theme_classic()

  structure(list(
    gam = m, curves = curves, grid = grid, observed_data = d, genotype_info = NULL,
    vars = list(time = time, response = response, treatment = treatment, environment = NULL,
                block = if (has_block) "block", unit = "unit", covariates = NULL, ge = NULL),
    settings = list(
      curve_model = "plot",
      response_scale = if (scale == 100) "percent" else "proportion",
      grid_n = grid_n, k_smooth = k_smooth, k_smooth_eff = k_eff, conf_level = conf_level,
      n_draws = n_draws, seed = seed, residual_sd_ratio = spread,
      formula = paste(deparse(form, width.cutoff = 500L), collapse = " ")),
    warnings_betar = character(), family_used = "gaussian", plot_mean = plot_mean,
    scores = scores, descriptor_intervals = intervals
  ), class = "functional_curves")
}
