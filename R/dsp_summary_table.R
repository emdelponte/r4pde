# Conventional scalar outcomes, optional inference and the numerical summary
# table behind plot_dsp_summary().

# ---- plot-level outcomes ----------------------------------------------------

# Check the column names and the mapping of experimental units to treatments and
# blocks. Argument errors stop here, before any model is fitted.
.dsp_check_design <- function(data, treatment, block, plot_id, environment,
                              inference, design, alpha) {
  for (arg in c("block", "plot_id")) {
    col <- get(arg)
    if (is.null(col)) next
    if (!is.character(col) || length(col) != 1L || !col %in% names(data)) {
      stop(sprintf("`%s` must name one column of `data`.", arg), call. = FALSE)
    }
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(design)) design <- match.arg(design, c("rcbd", "crd"))
  if (identical(design, "rcbd") && is.null(block)) {
    stop("`design = \"rcbd\"` needs `block`.", call. = FALSE)
  }
  if (identical(design, "crd") && !is.null(block)) {
    stop("`design = \"crd\"` ignores blocks, but `block` was given. ",
         "Drop `block` or use `design = \"rcbd\"`.", call. = FALSE)
  }
  if (inference == "tukey") {
    if (is.null(block) && is.null(design)) {
      stop("`inference = \"tukey\"` needs the experimental design: give `block` ",
           "for a randomized complete block design, or `design = \"crd\"` with ",
           "`plot_id` for a completely randomized design.", call. = FALSE)
    }
    if (identical(design, "crd") && is.null(plot_id)) {
      stop("`design = \"crd\"` needs `plot_id` to identify the experimental units.",
           call. = FALSE)
    }
    .dsp_need_inference_pkgs()
  }
  if (is.null(design) && !is.null(block)) design <- "rcbd"

  if (!is.null(plot_id)) {
    u <- .dsp_unit_id(data, environment, plot_id)
    for (col in c(treatment, block)) {
      pairs <- unique(data.frame(u = u, v = as.character(data[[col]])))
      bad <- unique(pairs$u[duplicated(pairs$u)])
      if (length(bad) > 0) {
        stop(sprintf(
          "Each experimental unit must have one value of '%s', but `plot_id` %s has several. Use identifiers that are unique across treatments and blocks.",
          col, paste(utils::head(bad, 3), collapse = ", ")), call. = FALSE)
      }
    }
  }
  design
}

.dsp_need_inference_pkgs <- function() {
  need <- c("emmeans", "multcompView")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) > 0) {
    stop("`inference = \"tukey\"` needs the package(s) ",
         paste(miss, collapse = ", "), ". Install them or use `inference = \"none\"`.",
         call. = FALSE)
  }
}

.dsp_unit_id <- function(data, environment, cols) {
  do.call(paste, c(lapply(c(environment, cols), function(z) as.character(data[[z]])),
                   sep = " | "))
}

# One row per experimental unit with AUDPC and final severity. Without `block`
# and `plot_id` the unit is the treatment mean curve (replicated = FALSE).
.dsp_plot_data <- function(data, time, response, treatment, environment,
                           block, plot_id) {
  env <- if (is.null(environment)) rep("all", nrow(data)) else as.character(data[[environment]])
  replicated <- !is.null(block) || !is.null(plot_id)
  unit <- if (!is.null(plot_id)) {
    .dsp_unit_id(data, environment, plot_id)
  } else {
    .dsp_unit_id(data, environment, c(treatment, block))
  }
  d <- data.frame(
    unit = unit, environment = env,
    treatment = as.character(data[[treatment]]),
    block = if (is.null(block)) NA_character_ else as.character(data[[block]]),
    time = as.numeric(data[[time]]), y = as.numeric(data[[response]]),
    stringsAsFactors = FALSE
  )
  d <- d[!is.na(d$treatment) & is.finite(d$time), , drop = FALSE]
  if (!is.null(block)) {
    if (anyNA(d$block)) {
      warning(sum(is.na(d$block)), " row(s) without a block are not used in the plot-level outcomes.",
              call. = FALSE)
      d <- d[!is.na(d$block), , drop = FALSE]
    }
  }
  # the observation window of each environment is set by all its assessments
  window <- lapply(split(d$time, d$environment), range)

  key <- paste(d$unit, d$time, sep = "\r")
  if (replicated && anyDuplicated(key[is.finite(d$y)])) {
    warning("Some experimental units have several observations at the same time; ",
            "they are averaged as subsamples.",
            if (is.null(plot_id)) " If they come from different plots, give `plot_id`.",
            call. = FALSE)
  }
  n_missing <- sum(!is.finite(d$y))
  d <- d[is.finite(d$y), , drop = FALSE]
  key <- paste(d$unit, d$time, sep = "\r")
  first <- !duplicated(key)
  m <- d[first, , drop = FALSE]
  m$y <- as.numeric(tapply(d$y, key, mean)[key[first]])

  out <- lapply(split(m, factor(m$unit, levels = unique(m$unit))), function(z) {
    w <- window[[z$environment[1]]]
    tol <- 1e-8 * max(1, diff(w))
    complete <- nrow(z) >= 2 && min(z$time) <= w[1] + tol && max(z$time) >= w[2] - tol
    at_end <- z$time >= w[2] - tol
    data.frame(
      unit = z$unit[1], environment = z$environment[1], treatment = z$treatment[1],
      block = z$block[1], n_assessments = nrow(z),
      time_first = min(z$time), time_last = max(z$time), complete_window = complete,
      audpc = if (complete) trapz_vec_internal(z$time, z$y) else NA_real_,
      final_severity = if (any(at_end)) z$y[at_end][1] else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  short <- out[!out$complete_window, , drop = FALSE]
  if (nrow(short) > 0) {
    warning(sprintf(
      "AUDPC is not computed for %d %s not assessed over the whole observation window (%s).",
      nrow(short), if (replicated) "experimental unit(s)" else "treatment mean curve(s)",
      paste(utils::head(unique(short$treatment), 5), collapse = ", ")), call. = FALSE)
  }
  if (replicated && n_missing > 0) {
    message(n_missing, " missing observation(s); gaps inside the observation window ",
            "are integrated linearly between the neighbouring assessments.")
  }
  attr(out, "replicated") <- replicated
  attr(out, "window") <- window
  tibble::as_tibble(out)
}

# Treatment means of a plot-level outcome. Across environments the mean of the
# environment means is used, and the reference mean is taken over the
# environments in which the treatment was observed (`ref`).
.dsp_scalar_means <- function(plot_data, outcome, trts, reference) {
  d <- plot_data[!is.na(plot_data[[outcome]]), , drop = FALSE]
  cell <- tapply(d[[outcome]], list(factor(d$treatment, levels = trts),
                                    factor(d$environment)), mean)
  n <- as.integer(table(factor(d$treatment, levels = trts)))
  est <- ref <- rep(NA_real_, length(trts))
  for (i in seq_along(trts)) {
    ok <- !is.na(cell[i, ])
    if (!any(ok)) next
    est[i] <- mean(cell[i, ok])
    ref[i] <- mean(cell[reference, ok])
  }
  data.frame(treatment = trts, n = n, mean = est, ref = ref, stringsAsFactors = FALSE)
}

.dsp_efficacy <- function(est, ref, label = NULL) {
  zero <- is.finite(ref) & ref <= 0
  if (any(zero) && !is.null(label)) {
    warning("The reference ", label, " is zero; control efficacy is not defined and is set to NA.",
            call. = FALSE)
  }
  out <- 100 * (1 - est / ref)
  out[zero] <- NA_real_
  out
}

# ---- inference --------------------------------------------------------------

.dsp_no_inference <- function(reason) list(available = FALSE, reason = reason)

# Linear model of one plot-level outcome, estimated marginal means, Tukey
# pairwise comparisons and compact letter display ("a" = lowest mean).
.dsp_tukey <- function(plot_data, outcome, trts, design, alpha) {
  d <- plot_data[!is.na(plot_data[[outcome]]), , drop = FALSE]
  n <- table(factor(d$treatment, levels = trts))
  if (length(trts) < 2) return(.dsp_no_inference("fewer than two treatments"))
  if (any(n < 2)) {
    return(.dsp_no_inference(paste0(
      "fewer than two experimental units with a valid value for: ",
      paste(trts[n < 2], collapse = ", "))))
  }
  df <- data.frame(y = d[[outcome]], treatment = factor(d$treatment, levels = trts))
  names(df)[1] <- outcome
  rhs <- "treatment"
  if (design == "rcbd") {
    df$block <- factor(d$block)
    if (nlevels(df$block) < 2) return(.dsp_no_inference("fewer than two blocks"))
    rhs <- c("treatment", "block")
  }
  fml <- stats::reformulate(rhs, response = outcome, env = globalenv())
  model <- stats::lm(fml, data = df)
  model$call$formula <- fml
  if (stats::df.residual(model) < 1) {
    return(.dsp_no_inference("no residual degrees of freedom"))
  }
  sigma <- sqrt(sum(stats::residuals(model)^2) / stats::df.residual(model))
  if (sigma <= 1e-8 * max(abs(df[[outcome]]), 1e-300)) {
    return(.dsp_no_inference("the experimental units of each treatment do not vary"))
  }
  em <- emmeans::emmeans(model, "treatment", data = df)
  emd <- as.data.frame(em)
  pw <- as.data.frame(emmeans::contrast(em, "pairwise", adjust = "tukey"))
  if (anyNA(emd$emmean) || anyNA(pw$p.value)) {
    return(.dsp_no_inference("some treatment contrasts are not estimable in this design"))
  }
  # contrasts follow the order of combn(); use positions, not the labels
  ij <- utils::combn(as.character(emd$treatment), 2)
  pairwise <- tibble::tibble(
    treatment_1 = ij[1, ], treatment_2 = ij[2, ], estimate = pw$estimate,
    se = pw$SE, df = pw$df, t_ratio = pw$t.ratio, p_adjusted = pw$p.value)
  est <- tibble::tibble(
    treatment = as.character(emd$treatment), estimate = emd$emmean, se = emd$SE,
    lower = emd$lower.CL, upper = emd$upper.CL,
    letters = .dsp_letters(pairwise, as.character(emd$treatment), emd$emmean, alpha))
  list(available = TRUE, reason = NULL, estimates = est, pairwise = pairwise,
       model = model, n = stats::setNames(as.integer(n), trts),
       df_residual = stats::df.residual(model))
}

.dsp_letters <- function(pairwise, trts, estimate, alpha) {
  id <- paste0("t", seq_along(trts))
  p <- stats::setNames(pairwise$p_adjusted,
                       paste(id[match(pairwise$treatment_1, trts)],
                             id[match(pairwise$treatment_2, trts)], sep = "-"))
  L <- multcompView::multcompLetters(p, threshold = alpha)$Letters[id]
  sets <- strsplit(gsub("[^A-Za-z]", "", L), "")
  seen <- unique(unlist(sets[order(estimate)]))
  new <- stats::setNames(seq_along(seen), seen)
  pool <- c(letters, LETTERS)
  vapply(sets, function(s) paste(pool[sort(new[s])], collapse = ""), "",
         USE.NAMES = FALSE)
}

# User-supplied comparisons; names produced by emmeans and multcomp::cld() are
# understood as well.
.dsp_external <- function(comparisons, treatment, trts, reference, means) {
  if (!is.data.frame(comparisons)) {
    stop("`comparisons` must be a data frame.", call. = FALSE)
  }
  pick <- function(candidates, what, required = TRUE) {
    hit <- intersect(candidates, names(comparisons))
    if (length(hit) == 0) {
      if (!required) return(NULL)
      stop(sprintf("`comparisons` needs a column with the %s (%s).", what,
                   paste0("'", candidates, "'", collapse = ", ")), call. = FALSE)
    }
    comparisons[[hit[1]]]
  }
  opt <- function(x) if (is.null(x)) rep(NA_real_, nrow(comparisons)) else as.numeric(x)
  d <- tibble::tibble(
    treatment = as.character(pick(unique(c(treatment, "treatment")), "treatment")),
    estimate = as.numeric(pick(c("estimate", "mean", "emmean"), "estimated mean")),
    se = opt(pick(c("se", "SE"), "", FALSE)),
    lower = opt(pick(c("lower", "lower.CL", "asymp.LCL"), "", FALSE)),
    upper = opt(pick(c("upper", "upper.CL", "asymp.UCL"), "", FALSE)),
    letters = gsub("\\s", "", as.character(pick(c("letters", "letter", ".group"), "grouping letters"))))
  outcome <- if ("outcome" %in% names(comparisons)) as.character(comparisons$outcome) else
    rep("audpc", nrow(d))
  bad <- setdiff(outcome, c("audpc", "final_severity"))
  if (length(bad) > 0) {
    stop("`comparisons$outcome` must be \"audpc\" or \"final_severity\".", call. = FALSE)
  }
  out <- list(audpc = .dsp_no_inference("no external comparisons for this outcome"),
              final_severity = .dsp_no_inference("no external comparisons for this outcome"))
  for (o in unique(outcome)) {
    e <- d[outcome == o, , drop = FALSE]
    if (anyDuplicated(e$treatment)) {
      stop("`comparisons` has more than one row per treatment for ", o, ".", call. = FALSE)
    }
    unknown <- setdiff(e$treatment, trts)
    missing <- setdiff(trts, e$treatment)
    if (length(unknown) > 0 || length(missing) > 0) {
      stop("The treatments of `comparisons` do not match the data.",
           if (length(unknown)) paste0(" Not in the data: ", paste(unknown, collapse = ", "), "."),
           if (length(missing)) paste0(" Without a comparison: ", paste(missing, collapse = ", "), "."),
           " The reference must be included.", call. = FALSE)
    }
    e <- e[match(trts, e$treatment), , drop = FALSE]
    if (any(!is.finite(e$estimate)) || any(is.na(e$letters) | e$letters == "")) {
      stop("`comparisons` has missing estimates or letters.", call. = FALSE)
    }
    obs <- means[[o]]$mean
    off <- stats::median(abs(e$estimate - obs) / pmax(abs(obs), 1e-8), na.rm = TRUE)
    if (is.finite(off) && off > 0.25) {
      warning(sprintf(
        "The estimates in `comparisons` differ from the observed means of %s by %.0f%% (median). Check that they refer to this outcome, on its original scale.",
        o, 100 * off), call. = FALSE)
    }
    out[[o]] <- list(available = TRUE, reason = NULL, estimates = e,
                     pairwise = NULL, model = NULL, n = NULL, df_residual = NA_real_)
  }
  out
}

# Assemble the `plot_data`, `scalar` and `inference` components of the object
.dsp_conventional <- function(data, reference, time, response, treatment, environment,
                              trts, block, plot_id, inference, design, alpha, comparisons) {
  pd <- .dsp_plot_data(data, time, response, treatment, environment, block, plot_id)
  outcomes <- c("audpc", "final_severity")
  means <- lapply(stats::setNames(outcomes, outcomes),
                  function(o) .dsp_scalar_means(pd, o, trts, reference))
  .dsp_efficacy(means$audpc$mean, means$audpc$ref, "AUDPC")  # warns when zero
  y <- suppressWarnings(as.numeric(data[[response]]))
  scale <- if (isTRUE(suppressWarnings(max(y, na.rm = TRUE)) <= 1)) "proportion" else "percent"

  inf <- list(method = inference, design = design, alpha = alpha)
  if (!is.null(comparisons)) {
    if (inference != "none") {
      stop("Give either `inference = \"tukey\"` or `comparisons`, not both.", call. = FALSE)
    }
    inf$method <- "external"
    inf$outcomes <- .dsp_external(comparisons, treatment, trts, reference, means)
  } else if (inference == "tukey") {
    if (!is.null(environment)) {
      none <- .dsp_no_inference(paste(
        "plots of several environments are not pooled as replicates; use",
        "`by_environment = TRUE` or give model-based `comparisons`"))
      inf$outcomes <- list(audpc = none, final_severity = none)
    } else {
      inf$outcomes <- lapply(stats::setNames(outcomes, outcomes), function(o)
        .dsp_tukey(pd, o, trts, design, alpha))
    }
    why <- vapply(inf$outcomes, function(z) if (z$available) "" else z$reason, "")
    lab <- c(audpc = "AUDPC", final_severity = "final severity")
    for (r in unique(why[why != ""])) {
      warning("Statistical inference is not available for ",
              paste(lab[names(why)[why == r]], collapse = " and "), ": ", r, ".", call. = FALSE)
    }
  } else {
    none <- .dsp_no_inference("no inference was requested")
    inf$outcomes <- list(audpc = none, final_severity = none)
  }
  list(plot_data = pd, scalar = means, inference = inf, treatments = trts,
       severity_scale = scale)
}

# ---- ranking ----------------------------------------------------------------

# Resolve the metrics that enter the mean functional rank and their direction
.dsp_rank_spec <- function(metrics, rank_metrics, rank_direction) {
  if (is.null(rank_metrics) && is.null(rank_direction)) {
    return(list(metrics = metrics, higher = stats::setNames(rep(TRUE, length(metrics)), metrics)))
  }
  if (is.null(rank_metrics)) rank_metrics <- metrics
  known <- c("protected_area", "mean_suppression", "max_suppression", "time_max_suppression",
             "persistence", "centroid", "energy", "early_area", "mid_area", "late_area",
             "late_decline_slope")
  if (!is.character(rank_metrics) || length(rank_metrics) == 0 || anyDuplicated(rank_metrics) ||
      !all(rank_metrics %in% known)) {
    stop("`rank_metrics` must be unique names among: ", paste(known, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!is.null(rank_direction) &&
      (is.null(names(rank_direction)) || !all(rank_direction %in% c("higher", "lower")) ||
       !all(names(rank_direction) %in% rank_metrics))) {
    stop("`rank_direction` must be a named vector of \"higher\" or \"lower\" for the metrics in `rank_metrics`.",
         call. = FALSE)
  }
  dir <- stats::setNames(rep(NA_character_, length(rank_metrics)), rank_metrics)
  dir[intersect(rank_metrics, c("protected_area", "mean_suppression", "max_suppression",
                                "persistence", "energy"))] <- "higher"
  dir[names(rank_direction)] <- as.character(rank_direction)
  if (anyNA(dir)) {
    stop("Give `rank_direction` (\"higher\" or \"lower\") for: ",
         paste(names(dir)[is.na(dir)], collapse = ", "),
         ". No direction is better for these metrics in general.", call. = FALSE)
  }
  list(metrics = rank_metrics, higher = dir == "higher")
}

# ---- curves and descriptors of one source -----------------------------------

# Fitted suppression curves on the scale of the response: functional_curves()
# models a proportion.
.dsp_response_curves <- function(dsp_curves, contrast) {
  dsp_obs <- suppressWarnings(max(contrast[["DSP"]], na.rm = TRUE))
  percent <- identical(dsp_curves$settings$response_scale, "percent") ||
    (is.finite(dsp_obs) && dsp_obs > 1)
  out <- dsp_curves$curves
  for (v in intersect(c("mu", "mu_lower", "mu_upper"), names(out))) {
    out[[v]] <- out[[v]] * (if (percent) 100 else 1)
  }
  out
}

.dsp_is_plot_model <- function(x) identical(x$parameters$curve_model, "plot")

.dsp_source <- function(x, curve_source) {
  p <- x$parameters
  rule <- if (is.null(p$persistence_rule)) "complete" else p$persistence_rule
  if (curve_source == "observed") {
    cv <- x$contrast
    val <- "DSP"
    # with the plot-level model `summary` describes the fitted curves
    metrics <- if (!.dsp_is_plot_model(x)) x$summary else
      functional_summary(cv, time = p$time, response = "DSP", treatment = p$treatment,
                         threshold = p$threshold, positive_only = FALSE,
                         persistence_rule = rule)
  } else {
    cv <- .dsp_response_curves(x$dsp_curves, x$contrast)
    val <- "mu"
    metrics <- if (!is.null(p$environment) || .dsp_is_plot_model(x)) x$summary else
      functional_summary(cv, time = p$time, response = "mu", treatment = p$treatment,
                         threshold = p$threshold, persistence_rule = rule)
  }
  curves <- data.frame(treatment = as.character(cv[[p$treatment]]),
                       time = as.numeric(cv[[p$time]]), dsp = as.numeric(cv[[val]]),
                       stringsAsFactors = FALSE)
  curves <- curves[is.finite(curves$dsp), , drop = FALSE]
  list(curves = curves[order(curves$treatment, curves$time), , drop = FALSE],
       metrics = tibble::as_tibble(unclass(metrics)))
}

# Observed mean contrasts exist only within one experiment
.dsp_resolve_source <- function(x, curve_source) {
  pooled <- !is.null(x$parameters$environment)
  if (is.null(curve_source)) {
    return(if (pooled || .dsp_is_plot_model(x)) "smoothed" else "observed")
  }
  curve_source <- match.arg(curve_source, c("observed", "smoothed"))
  if (pooled && curve_source == "observed") {
    stop("The joint analysis of several environments describes the fitted curves; ",
         "use `curve_source = \"smoothed\"`, or `by_environment = TRUE` for observed curves ",
         "of each environment.", call. = FALSE)
  }
  curve_source
}

# ---- summary table ----------------------------------------------------------

.dsp_order_choices <- c("efficacy", "audpc", "final_severity", "protected_area",
                        "max_suppression", "persistence", "centroid", "mean_rank",
                        "profile", "original")

.dsp_check_object <- function(x) {
  if (!inherits(x, "functional_suppression_profiles")) {
    stop("`object` must be a result of functional_suppression_profiles().", call. = FALSE)
  }
  if (is.null(x$conventional)) {
    stop("This object was created by an earlier version of r4pde and has no conventional ",
         "outcomes. Run functional_suppression_profiles() again.", call. = FALSE)
  }
}

# Select one environment of a list object
.dsp_pick_environment <- function(x, environment) {
  if (inherits(x, "functional_suppression_profiles_list")) {
    if (is.null(environment)) {
      if (length(x) == 1) return(x[[1]])
      stop("The object holds several environments; choose one with `environment`: ",
           paste(names(x), collapse = ", "), ".", call. = FALSE)
    }
    environment <- as.character(environment)
    if (length(environment) != 1L || !environment %in% names(x)) {
      stop("`environment` must be one of: ", paste(names(x), collapse = ", "), ".", call. = FALSE)
    }
    return(x[[environment]])
  }
  if (!is.null(environment)) {
    stop("`environment` selects a result of `by_environment = TRUE`; this object is a single analysis.",
         call. = FALSE)
  }
  x
}

#' Numerical summary of functional suppression profiles
#'
#' @description
#' One row per treatment with the conventional outcomes (AUDPC, final severity,
#' control efficacy and, when available, statistical letters) and the functional
#' descriptors of the Disease Suppression Profiles. It is the table drawn by
#' [plot_dsp_summary()]; all columns are unrounded, so it can be written to a
#' file with [utils::write.csv()].
#'
#' @param object An object returned by [functional_suppression_profiles()]. With
#'   `by_environment = TRUE`, choose the environment with `environment`.
#' @param order_by Order of the treatments: `"efficacy"` (default),
#'   `"protected_area"`, `"max_suppression"` or `"persistence"` (decreasing);
#'   `"audpc"`, `"final_severity"`, `"mean_rank"` or `"centroid"` (increasing);
#'   `"profile"` (functional profile, then efficacy); or `"original"` (order in
#'   the data). Increasing centroid means earlier suppression first, not better
#'   first. The reference is always the last row.
#' @param efficacy_basis Outcome used for control efficacy and for the letters:
#'   `"audpc"` (default) or `"final_severity"`.
#' @param curve_source Curves described by the functional columns:
#'   `"observed"` (treatment mean contrasts at the assessment times) or
#'   `"smoothed"` (curves fitted by [functional_curves()]). The default is
#'   `"observed"`, except in the joint analysis of several environments, where
#'   only the fitted curves are available, and with `curve_model = "plot"`,
#'   where `"smoothed"` are the curves of the plot-level model.
#' @param environment Name of the environment, for a result of
#'   `by_environment = TRUE`.
#'
#' @details
#' Control efficacy is `100 * (1 - outcome / reference outcome)`; negative values
#' are kept. AUDPC is computed per experimental unit with the trapezoidal rule
#' and then averaged. With valid statistical inference, `audpc` and
#' `final_severity` are the estimated means to which the letters refer (equal to
#' the arithmetic means in balanced data), and `audpc_observed` and
#' `final_severity_observed` keep the arithmetic means. In a joint analysis of
#' several environments, each mean is the average of the environment means, and
#' efficacy uses the reference in the environments where the treatment was
#' present.
#'
#' The functional descriptors are those of [functional_summary()], and
#' `mean_rank` is recomputed from the descriptors of the selected
#' `curve_source`. `persistence_limited` is `TRUE` when suppression is above the
#' threshold at the last time point, so that its duration is limited by the
#' observation period.
#'
#' @return A tibble with the columns `treatment`, `reference`, `n_rep` (`NA`
#'   when experimental units were not identified), `audpc`, `final_severity`,
#'   `efficacy`, `statistical_letters`, `protected_area`, `max_suppression`,
#'   `time_max_suppression`, `persistence`, `persistence_limited`, `centroid`,
#'   `mean_rank`, `profile`, `audpc_observed`, `final_severity_observed`,
#'   `efficacy_basis` and `curve_source`. With `curve_model = "plot"` and the
#'   smoothed curves, also `protected_area_lower`, `protected_area_upper`,
#'   `persistence_lower`, `persistence_upper`, `centroid_lower` and
#'   `centroid_upper`, the limits at the chosen `conf_level`.
#' @seealso [plot_dsp_summary()], [functional_suppression_profiles()]
#' @examples
#' \donttest{
#' dat <- simulate_dsp_data(seed = 123)
#' fsp <- functional_suppression_profiles(dat, reference = "Control",
#'                                        block = "rep", k = 2)
#' summary_dsp_table(fsp)
#' summary_dsp_table(fsp, order_by = "persistence", curve_source = "smoothed")
#' }
#' @export
summary_dsp_table <- function(object, order_by = "efficacy",
                              efficacy_basis = c("audpc", "final_severity"),
                              curve_source = NULL, environment = NULL) {
  x <- .dsp_pick_environment(object, environment)
  .dsp_check_object(x)
  .dsp_table(x, match.arg(order_by, .dsp_order_choices), match.arg(efficacy_basis),
             .dsp_resolve_source(x, curve_source))
}

.dsp_table <- function(x, order_by, efficacy_basis, curve_source) {
  cv <- x$conventional
  trts <- cv$treatments
  p <- x$parameters
  src <- .dsp_source(x, curve_source)
  met <- src$metrics
  met_id <- as.character(met[[p$treatment]])

  # mean rank from the descriptors of the same source
  rk <- rep(NA_real_, length(trts))
  used <- intersect(p$rank_metrics, names(met))
  if (length(used) > 0) {
    r <- rank_dsp(met, metrics = used, higher_is_better = p$rank_higher[used])
    rk <- r$average_rank[match(trts, met_id)]
    rk[is.nan(rk)] <- NA_real_
  }

  val <- function(o) {
    inf <- x$inference$outcomes[[o]]
    m <- cv$scalar[[o]]
    if (isTRUE(inf$available)) {
      e <- inf$estimates$estimate[match(trts, inf$estimates$treatment)]
      list(mean = e, ref = rep(e[trts == x$reference], length(trts)),
           letters = inf$estimates$letters[match(trts, inf$estimates$treatment)])
    } else {
      list(mean = m$mean, ref = m$ref, letters = rep(NA_character_, length(trts)))
    }
  }
  v <- list(audpc = val("audpc"), final_severity = val("final_severity"))
  b <- v[[efficacy_basis]]
  eff <- .dsp_efficacy(b$mean, b$ref,
                       if (efficacy_basis == "final_severity") "final severity")

  last <- vapply(trts, function(tr) {
    y <- src$curves$dsp[src$curves$treatment == tr]
    if (length(y) == 0) NA else y[length(y)] > p$threshold
  }, NA, USE.NAMES = FALSE)
  col <- function(name) met[[name]][match(trts, met_id)]
  tab <- tibble::tibble(
    treatment = trts,
    reference = trts == x$reference,
    n_rep = if (isTRUE(attr(cv$plot_data, "replicated"))) cv$scalar[[efficacy_basis]]$n else NA_integer_,
    audpc = v$audpc$mean,
    final_severity = v$final_severity$mean,
    efficacy = eff,
    statistical_letters = b$letters,
    protected_area = col("protected_area"),
    max_suppression = col("max_suppression"),
    time_max_suppression = col("time_max_suppression"),
    persistence = col("persistence"),
    persistence_limited = last,
    centroid = col("centroid"),
    mean_rank = rk,
    profile = x$profiles$profile[match(trts, as.character(x$profiles[[p$treatment]]))],
    audpc_observed = cv$scalar$audpc$mean,
    final_severity_observed = cv$scalar$final_severity$mean,
    efficacy_basis = efficacy_basis,
    curve_source = curve_source
  )
  if (.dsp_is_plot_model(x) && curve_source == "smoothed") {
    iv <- x$dsp_curves$descriptor_intervals
    i <- match(trts, as.character(iv[[p$treatment]]))
    for (v in setdiff(names(iv), p$treatment)) tab[[v]] <- iv[[v]][i]
  }
  # the reference is the baseline of efficacy and of the suppression curves
  tab$efficacy[tab$reference] <- NA_real_

  key <- switch(order_by,
    original = seq_along(trts),
    profile = as.integer(tab$profile),
    audpc = , final_severity = , mean_rank = , centroid = tab[[order_by]],
    -tab[[order_by]])
  second <- if (order_by == "profile") -tab$efficacy else seq_along(trts)
  tab[order(tab$reference, key, second, na.last = TRUE), , drop = FALSE]
}
