#' Functional suppression profiles of disease control treatments
#'
#' @description
#' Computes disease suppression trajectories relative to a reference treatment, estimates functional distances among suppression curves, clusters treatments according to their temporal suppression profiles, and summarizes each profile using functional suppression metrics.
#'
#' @details 
#' A Functional Suppression Profile (FSP) is the temporal trajectory of disease 
#' suppression produced by a treatment relative to an untreated or reference control. 
#' Functional distances and hierarchical clustering are computed from smoothed disease 
#' suppression trajectories rather than raw observed suppression values. Functional 
#' summary metrics are subsequently used to interpret the resulting suppression profiles.
#'
#' The workflow includes contrasting treatments against a reference, fitting functional 
#' curves, calculating distances, clustering, and summarizing the suppression using 
#' metrics like protected area, maximum suppression, and persistence.
#' 
#' Treatments belonging to the same functional suppression profile are displayed using 
#' the same colour throughout all graphical summaries. This visual consistency facilitates 
#' interpretation of the relationship between suppression trajectories, functional clustering, 
#' and suppression metrics.
#' 
#' The \code{classification} table combines functional profile membership, suppression metrics, 
#' and mean functional rank. Functional profiles are defined from distances among smoothed 
#' suppression trajectories, whereas mean rank summarizes the overall performance across 
#' functional suppression metrics.
#'
#' @param data A data frame or tibble containing the disease progress data.
#' @param reference Character string specifying the reference treatment name.
#' @param time Character string specifying the time column. Default is \code{"time"}.
#' @param response Character string specifying the response column. Default is \code{"severity"}.
#' @param treatment Character string specifying the treatment column. Default is \code{"treatment"}.
#' @param environment Character string specifying the environment column (optional).
#' @param by_environment Logical; if \code{TRUE}, the analysis is run separately for each environment. Default is \code{FALSE}.
#' @param env_ref Character string specifying the reference environment for joint analysis (optional).
#' @param env_smooth Logical; passed to \code{\link{functional_curves}}. If \code{TRUE} and
#'   \code{environment} is given, the environment random intercept is replaced by a random
#'   environment factor-smooth over time. Default is \code{FALSE}.
#' @param ge_term Treatment-by-environment term passed to \code{\link{functional_curves}}:
#'   \code{"none"} (default), \code{"intercept"} (a random intercept per treatment x environment
#'   suppression curve) or \code{"smooth"} (a random factor-smooth over time per treatment x
#'   environment curve). Requires \code{environment} and \code{by_environment = FALSE}. The
#'   treatment mean suppression curves average the treatment x environment deviations over the
#'   environments in which each treatment was observed, as in \code{\link{functional_instability}}.
#' @param k_ge Basis dimension (over time) for the treatment x environment factor-smooth used
#'   when \code{ge_term = "smooth"}. Default is \code{4}.
#' @param threshold Numeric threshold for the persistence metric, in the units of
#'   \code{response}. Default is \code{5}. When \code{environment} is given, the metrics are
#'   computed from the fitted suppression curves, which are returned to the scale of
#'   \code{response} first, so the threshold and the metrics keep the same units with and
#'   without \code{environment}.
#' @param metrics Character vector of metrics to include in the ranking. Default is \code{c("protected_area", "max_suppression", "persistence", "centroid")}.
#' @param dist_method Character string specifying the distance method. Default is \code{"euclidean"}.
#' @param hclust_method Character string specifying the hierarchical clustering method. Default is \code{"average"}.
#' @param k Integer specifying the number of functional profiles to create, or \code{"auto"} (default). When \code{"auto"}, the optimal number of profiles is estimated by maximizing the average silhouette width.
#' @param cut_height Numeric specifying the cut height for clustering. If provided, overrides \code{k}.
#' @param rank_metrics Optional character vector of the metrics that enter the mean functional
#'   rank. \code{NULL} (default) ranks \code{metrics}, all with higher values as better, as in
#'   earlier versions. Metrics left out, such as the centroid, stay in the results as
#'   descriptors.
#' @param rank_direction Optional named character vector giving the preferred direction,
#'   \code{"higher"} or \code{"lower"}, of the metrics in \code{rank_metrics}. When
#'   \code{rank_metrics} is used, area, maximum and persistence metrics default to
#'   \code{"higher"}; any other metric, including \code{"centroid"}, needs an explicit
#'   direction, because neither early nor late suppression is better in general.
#' @param block Optional name of the block column. Each treatment within a block is an
#'   experimental unit unless \code{plot_id} is given.
#' @param plot_id Optional name of the column that identifies the experimental units (plots).
#'   Each unit must have one treatment and one block.
#' @param inference Statistical inference on the plot-level AUDPC and final severity:
#'   \code{"none"} (default) or \code{"tukey"}. See Details.
#' @param design Experimental design for \code{inference = "tukey"}: \code{"rcbd"} (used when
#'   \code{block} is given) or \code{"crd"}, which must be requested explicitly and needs
#'   \code{plot_id}.
#' @param alpha Significance level of the comparisons. Default is \code{0.05}.
#' @param comparisons Optional data frame with treatment comparisons from another model, for
#'   example a mixed model across environments. It needs one row per treatment, including the
#'   reference, with the treatment, the estimated mean (\code{estimate}, \code{mean} or
#'   \code{emmean}) on the original scale and the grouping letters (\code{letters},
#'   \code{letter} or \code{.group}); \code{se}, \code{lower} and \code{upper} are optional. A
#'   column \code{outcome} tells \code{"audpc"} (assumed when absent) from
#'   \code{"final_severity"}. With \code{by_environment = TRUE} it also needs the
#'   environment column.
#' @param curve_model Model of the smoothed suppression curves: \code{"contrast"} (default)
#'   smooths the mean contrasts with \code{\link{functional_curves}}; \code{"plot"} fits a GAM to
#'   the severity of the plots and takes the difference between the curves of the reference and
#'   of each treatment. See the section on the plot-level model.
#' @param persistence_rule How the persistence of observed and smoothed curves treats the
#'   intervals in which the threshold is crossed: \code{"complete"} (default) leaves them out,
#'   \code{"linear"} counts their part above the threshold. See \code{\link{functional_summary}}.
#'   The fitted curves of \code{curve_model = "plot"} always use \code{"linear"}.
#' @param conf_level Confidence level of the bands and intervals of \code{curve_model = "plot"}.
#' @param n_draws Number of draws from the distribution of the coefficients used for the bands
#'   and intervals of \code{curve_model = "plot"}.
#' @param seed Seed of these draws, or \code{NULL} to use the current random stream. The random
#'   stream of the session is restored afterwards.
#' @param ... Additional arguments passed to \code{\link{functional_contrast}} and
#'   \code{\link{functional_curves}}. With \code{curve_model = "plot"} only \code{k_smooth} (basis
#'   dimension over time, default 10) and \code{grid_n} (points of the prediction grid, default
#'   140) are accepted.
#'
#' @section Plot-level model:
#' With \code{curve_model = "plot"}, severity is modelled by \code{\link[mgcv]{gam}} (Gaussian,
#' REML) with one smooth over time per treatment, including the reference, and random intercepts
#' for blocks and plots. The suppression curve is the difference between two fitted curves, so it
#' can be negative and its uncertainty reflects the replication in the trial. It needs
#' \code{block} or \code{plot_id}, at least two plots per treatment and four assessment times.
#' It is available for one trial or with \code{by_environment = TRUE}.
#'
#' \code{summary}, \code{classification}, the ranking, the distances and, by default,
#' \code{summary_table} then describe the fitted curves. Negative suppression is kept in the
#' protected area, for the observed curves as well (\code{curve_source = "observed"}). The centroid
#' uses only the positive part of the curves, so it is the mean time of positive suppression and
#' always falls within the observation period. It is \code{NA}, and does not enter the mean rank,
#' when suppression never exceeds \code{threshold}.
#'
#' \code{summary_table} gains lower and upper limits for the protected area, persistence and
#' centroid, and \code{dsp_curves$curves} the pointwise limits \code{mu_lower} and
#' \code{mu_upper}. The limits come from simulated coefficients and include the uncertainty of the
#' smoothing parameters. No interval is given for the maximum, whose intervals were too narrow in
#' simulations, nor for the centroid when it is \code{NA} or when the interval of the protected
#' area includes zero or is negative. With four or five assessments the intervals can cover less
#' than the nominal level, above all those of the centroid. The intervals describe each treatment
#' separately; overlapping or separate
#' intervals are not a test of the difference between treatments.
#'
#' The model assumes constant residual variance and independent errors within plots over time. A
#' warning is given when the residuals vary clearly more at high severity; the intervals are then
#' approximate.
#'
#' @section Conventional outcomes and statistical inference:
#' AUDPC (trapezoidal rule, actual assessment times) and final severity are computed for each
#' experimental unit, identified by \code{plot_id} or by treatment and block. Without either,
#' they are computed from the treatment mean curves and no replication is reported. Units that
#' were not assessed at both ends of the observation window get no AUDPC, with a warning, so
#' that areas over different periods are never compared; gaps inside the window are
#' integrated linearly.
#'
#' With \code{inference = "tukey"}, each outcome is analysed with
#' \code{lm(outcome ~ treatment + block)}, or \code{lm(outcome ~ treatment)} for
#' \code{design = "crd"}. Estimated marginal means of all treatments, including the reference,
#' are compared with Tukey-adjusted pairwise tests, and the letter \code{a} marks the lowest
#' mean. The models assume independent experimental units, additive block effects and
#' approximately normal residuals with equal variance; they are kept in
#' \code{inference$outcomes$audpc$model} and \code{inference$outcomes$final_severity$model} for
#' diagnostics such as \code{plot()}. Severity data often have a smaller variance under strong
#' control, so check the residuals. Repeated assessments are never used as replicates. Each
#' treatment needs at least two units; when the analysis is not possible a warning gives the
#' reason and no letters are produced. Treatments that share a letter did not differ at level
#' \code{alpha}, which does not show that they are equivalent.
#'
#' Plots of several environments are not pooled: use \code{by_environment = TRUE} for one
#' analysis per environment, or \code{comparisons} for model-based means across environments.
#'
#' @return A list of class \code{"functional_suppression_profiles"} containing:
#' \itemize{
#'   \item \code{call}: The matched call.
#'   \item \code{reference}: The reference treatment name.
#'   \item \code{contrast}: The contrast data from \code{functional_contrast}.
#'   \item \code{dsp_curves}: The fitted curves from \code{functional_curves}.
#'   \item \code{distances}: The distances object from \code{functional_distances}.
#'   \item \code{hclust}: The hierarchical clustering object.
#'   \item \code{clusters}: A tibble with treatment cluster assignments (internal).
#'   \item \code{profiles}: A lightweight tibble mapping treatments to profiles.
#'   \item \code{classification}: A tibble with the final classification combining profiles, mean rank, and functional metrics, ordered by mean rank.
#'   \item \code{summary}: A tibble with functional summary metrics.
#'   \item \code{ranking}: A tibble with metric rankings.
#'   \item \code{cluster_summary}: A tibble combining metrics, ranks, and cluster assignments.
#'   \item \code{summary_table}: The numerical summary of \code{\link{summary_dsp_table}}, with
#'     conventional outcomes and functional descriptors.
#'   \item \code{conventional}: A list with \code{plot_data} (AUDPC and final severity per
#'     experimental unit) and the treatment means.
#'   \item \code{inference}: A list with the method, design, \code{alpha} and, per outcome, the
#'     estimated means, letters, pairwise comparisons and fitted model, or the reason why
#'     inference is not available.
#'   \item \code{parameters}: A list of input parameters.
#' }
#'
#' @export
#' @seealso \code{\link{functional_contrast}}, \code{\link{functional_curves}}, \code{\link{functional_distances}}, \code{\link{functional_summary}}, \code{\link{rank_dsp}}, \code{\link{plot_dendrogram}}, \code{\link{plot_dsp_summary}}, \code{\link{summary_dsp_table}}
#'
#' @examples
#' \dontrun{
#' sim_dat <- tibble::tibble(
#'   treatment = rep(c("Control", "A", "B", "C"), each = 6),
#'   time = rep(seq(0, 25, by = 5), times = 4),
#'   severity = c(
#'     c(5, 10, 20, 35, 50, 65),
#'     c(3, 5, 10, 18, 30, 40),
#'     c(4, 6, 12, 22, 35, 45),
#'     c(2, 4, 8, 14, 22, 32)
#'   )
#' )
#' fsp <- functional_suppression_profiles(
#'   data = sim_dat,
#'   reference = "Control",
#'   time = "time",
#'   response = "severity",
#'   treatment = "treatment",
#'   threshold = 5,
#'   k = 2
#' )
#'
#' fsp
#' summary(fsp)
#' plot(fsp, type = "dendrogram")
#' plot(fsp, type = "profiles")
#' plot(fsp, type = "heatmap")
#' plot(fsp, type = "rank")
#' }
functional_suppression_profiles <- function(
    data,
    reference,
    time = "time",
    response = "severity",
    treatment = "treatment",
    environment = NULL,
    by_environment = FALSE,
    env_ref = NULL,
    env_smooth = FALSE,
    ge_term = c("none", "intercept", "smooth"),
    k_ge = 4,
    threshold = 5,
    metrics = c("protected_area", "max_suppression", "persistence", "centroid"),
    dist_method = "euclidean",
    hclust_method = "average",
    k = "auto",
    cut_height = NULL,
    rank_metrics = NULL,
    rank_direction = NULL,
    block = NULL,
    plot_id = NULL,
    inference = c("none", "tukey"),
    design = NULL,
    alpha = 0.05,
    comparisons = NULL,
    curve_model = c("contrast", "plot"),
    persistence_rule = c("complete", "linear"),
    conf_level = 0.95,
    n_draws = 1000,
    seed = 1,
    ...
) {
  
  if (!requireNamespace("tibble", quietly = TRUE)) {
    stop("Package 'tibble' is required.")
  }
  
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required.")
  }
  
  if (!requireNamespace("stats", quietly = TRUE)) {
    stop("Package 'stats' is required.")
  }

  ge_term <- match.arg(ge_term)
  inference <- match.arg(inference)
  curve_model <- match.arg(curve_model)
  persistence_rule <- match.arg(persistence_rule)
  if (curve_model == "plot") {
    .dsp_check_plot_model(list(...), block, plot_id, environment, by_environment,
                          conf_level, n_draws)
  }
  rank_spec <- .dsp_rank_spec(metrics, rank_metrics, rank_direction)
  if (!is.character(treatment) || length(treatment) != 1L || !treatment %in% names(data)) {
    stop(sprintf("Treatment column '%s' not found in data.", treatment))
  }
  if (isTRUE(by_environment) && (isTRUE(env_smooth) || ge_term != "none")) {
    warning("`env_smooth` and `ge_term` are ignored when `by_environment = TRUE` ",
            "(each environment is analysed separately).", call. = FALSE)
    env_smooth <- FALSE
    ge_term <- "none"
  }

  if (isTRUE(by_environment)) {
    if (is.null(environment)) {
      stop("`environment` must be specified if `by_environment = TRUE`.")
    }
    if (!environment %in% names(data)) {
      stop(sprintf("Environment column '%s' not found in data.", environment))
    }
    
    if (is.data.frame(comparisons) && !environment %in% names(comparisons)) {
      stop(sprintf("`comparisons` needs the environment column '%s' when `by_environment = TRUE`.",
                   environment), call. = FALSE)
    }
    env_levels <- unique(as.character(data[[environment]]))
    res_list <- lapply(env_levels, function(env_level) {
      env_data <- data[data[[environment]] == env_level, , drop = FALSE]
      functional_suppression_profiles(
        data = env_data,
        reference = reference,
        time = time,
        response = response,
        treatment = treatment,
        environment = NULL,
        by_environment = FALSE,
        env_ref = NULL,
        threshold = threshold,
        metrics = metrics,
        dist_method = dist_method,
        hclust_method = hclust_method,
        k = k,
        cut_height = cut_height,
        rank_metrics = rank_metrics,
        rank_direction = rank_direction,
        block = block,
        plot_id = plot_id,
        inference = inference,
        design = design,
        alpha = alpha,
        comparisons = if (is.data.frame(comparisons)) {
          comparisons[as.character(comparisons[[environment]]) == env_level, , drop = FALSE]
        } else comparisons,
        curve_model = curve_model,
        persistence_rule = persistence_rule,
        conf_level = conf_level,
        n_draws = n_draws,
        seed = seed,
        ...
      )
    })
    names(res_list) <- env_levels
    class(res_list) <- "functional_suppression_profiles_list"
    return(res_list)
  }

  design <- .dsp_check_design(data, treatment, block, plot_id, environment,
                              inference, design, alpha)
  trt_order <- if (is.factor(data[[treatment]])) {
    levels(droplevels(data[[treatment]]))
  } else {
    unique(as.character(stats::na.omit(data[[treatment]])))
  }

  # Ensure treatment is character to avoid issues
  if (is.factor(data[[treatment]])) {
    data[[treatment]] <- as.character(data[[treatment]])
  }
  
  # Step 1: Functional contrast
  contrast <- functional_contrast(
    data = data,
    reference = reference,
    time = time,
    response = response,
    treatment = treatment,
    group = environment,
    ...
  )
  
  conventional <- .dsp_conventional(
    data = data, reference = reference, time = time, response = response,
    treatment = treatment, environment = environment, trts = trt_order,
    block = block, plot_id = plot_id, inference = inference, design = design,
    alpha = alpha, comparisons = comparisons
  )

  # Step 2: Functional curves for DSP
  # functional_curves uses character variables for column names
  dsp_curves <- if (curve_model == "plot") .dsp_plot_curves(
    data = data, reference = reference, time = time, response = response,
    treatment = treatment, block = block, plot_id = plot_id, trts = trt_order,
    threshold = threshold, severity_scale = conventional$severity_scale,
    conf_level = conf_level, n_draws = n_draws, seed = seed, ...
  ) else functional_curves(
    data = contrast,
    time = time,
    response = "DSP",
    treatment = treatment,
    environment = environment,
    env_ref = env_ref,
    env_smooth = env_smooth,
    ge_term = ge_term,
    k_ge = k_ge,
    ...
  )
  
  # Determine k for functional_distances and cutree
  n_treatments <- length(unique(dsp_curves$curves[[treatment]]))
  
  if (is.null(cut_height)) {
    if (is.null(k) || identical(k, "auto")) {
      if (n_treatments >= 6) {
        pass_k <- 4
      } else {
        pass_k <- min(3, max(1, n_treatments - 1))
      }
    } else {
      pass_k <- min(k, n_treatments - 1)
    }
    pass_k <- max(1, pass_k)
  } else {
    pass_k <- min(4, n_treatments)
  }

  # Step 3: Functional distances
  distances <- functional_distances(
    dsp_curves,
    hc_method = hclust_method,
    cluster_k = pass_k
  )
  
  # Step 4: Hierarchical clustering
  dist_mat <- distances$distance_matrix
  if (is.null(dist_mat) && !is.null(distances$curve_distance)) dist_mat <- distances$curve_distance
  if (is.null(dist_mat)) dist_mat <- as.matrix(stats::dist(dsp_curves$curves_summary))
  
  if (!is.null(distances$hc)) {
    hc <- distances$hc
  } else if (!is.null(distances$hclust)) {
    hc <- distances$hclust
  } else {
    hc <- stats::hclust(stats::as.dist(dist_mat), method = hclust_method)
  }
  
  # Step 5: Cluster assignment
  sil_obj <- NULL
  sil_avg <- NA
  
  if (!is.null(cut_height)) {
    clusters <- stats::cutree(hc, h = cut_height)
    final_k <- length(unique(clusters))
  } else if (identical(k, "auto")) {
    if (!requireNamespace("cluster", quietly = TRUE)) {
      warning("Package 'cluster' is required for automatic profile estimation. Defaulting to k = 3.")
      final_k <- min(3, max(1, n_treatments - 1))
      clusters <- stats::cutree(hc, k = final_k)
    } else {
      max_k <- min(10, n_treatments - 1)
      if (max_k < 2) {
        final_k <- 1
        clusters <- stats::cutree(hc, k = final_k)
      } else {
        k_values <- 2:max_k
        avg_widths <- numeric(length(k_values))
        for (i in seq_along(k_values)) {
          clust <- stats::cutree(hc, k = k_values[i])
          sil <- cluster::silhouette(clust, stats::as.dist(dist_mat))
          avg_widths[i] <- mean(sil[, "sil_width"])
        }
        best_idx <- which.max(avg_widths)
        final_k <- k_values[best_idx]
        clusters <- stats::cutree(hc, k = final_k)
        sil_obj <- cluster::silhouette(clusters, stats::as.dist(dist_mat))
        sil_avg <- avg_widths[best_idx]
      }
    }
  } else {
    final_k <- k
    clusters <- stats::cutree(hc, k = final_k)
    # The silhouette is undefined when every treatment is its own profile
    # (k equal to the number of treatments); cluster::silhouette() returns NA.
    if (final_k > 1 && final_k < n_treatments && requireNamespace("cluster", quietly = TRUE)) {
      sil_obj <- cluster::silhouette(clusters, stats::as.dist(dist_mat))
      if (is.matrix(sil_obj)) {
        sil_avg <- mean(sil_obj[, "sil_width"])
      } else {
        sil_obj <- NULL
      }
    }
  }
  
  cluster_table <- tibble::tibble(
    !!treatment := names(clusters),
    cluster = clusters
  )
  
  # Convert numeric clusters to Roman numerals
  k_unique <- length(unique(cluster_table$cluster))
  cluster_labels <- paste("Profile", utils::as.roman(cluster_table$cluster))
  cluster_table$cluster <- factor(cluster_labels, levels = paste("Profile", utils::as.roman(sort(unique(cluster_table$cluster)))))
  
  # Generate palette
  cluster_palette <- grDevices::hcl(h = seq(15, 375, length.out = k_unique + 1)[1:k_unique], l = 65, c = 100)
  names(cluster_palette) <- levels(cluster_table$cluster)
  
  # Update distances object to use roman numerals
  if (!is.null(distances$clusters)) {
    distances$clusters$cluster <- cluster_table$cluster[match(distances$clusters[[treatment]], cluster_table[[treatment]])]
  }
  
  # Ensure treatment is character in cluster table
  cluster_table[[treatment]] <- as.character(cluster_table[[treatment]])
  
  # Step 6: Functional summary
  if (!is.null(environment)) {
    # functional_curves() models the response as a proportion; return the fitted
    # curves to the scale of `response` so that `threshold` and the metrics have
    # the same units as in the analysis without environment.
    summary_df <- functional_summary(
      object = .dsp_response_curves(dsp_curves, contrast),
      time = time,
      response = "mu",
      treatment = treatment,
      threshold = threshold,
      persistence_rule = persistence_rule
    )
  } else if (curve_model == "plot") {
    summary_df <- functional_summary(
      object = .dsp_response_curves(dsp_curves, contrast),
      time = time,
      response = "mu",
      treatment = treatment,
      threshold = threshold,
      positive_only = FALSE,
      persistence_rule = "linear"
    )
  } else {
    summary_df <- functional_summary(
      object = contrast,
      time = time,
      response = "DSP",
      treatment = treatment,
      threshold = threshold,
      persistence_rule = persistence_rule
    )
  }
  
  # Step 7: Ranking
  # Only use metrics that exist in summary_df
  available_metrics <- intersect(metrics, names(summary_df))
  ranked_metrics <- intersect(rank_spec$metrics, names(summary_df))
  if (length(available_metrics) < length(metrics)) {
    missing <- setdiff(metrics, names(summary_df))
    warning("Some metrics are missing from the summary and will be dropped: ", paste(missing, collapse = ", "))
  }
  
  if (length(ranked_metrics) > 0) {
    ranking <- rank_dsp(
      summary_data = summary_df,
      metrics = ranked_metrics,
      higher_is_better = rank_spec$higher[ranked_metrics]
    )
    
    # Extract only ranking variables and rename average_rank to mean_rank
    rank_cols <- intersect(names(ranking), c(paste0("rank_", ranked_metrics), "average_rank"))
    ranking <- ranking |>
      dplyr::select(dplyr::all_of(c(treatment, rank_cols)))
    
    if ("average_rank" %in% names(ranking)) {
      ranking <- ranking |> dplyr::rename(mean_rank = "average_rank")
    }
  } else {
    ranking <- tibble::tibble(!!treatment := summary_df[[treatment]])
  }
  
  # Ensure treatment column is character in all tables before joining
  summary_df[[treatment]] <- as.character(summary_df[[treatment]])
  if (treatment %in% names(ranking)) {
     ranking[[treatment]] <- as.character(ranking[[treatment]])
  }
  
  # Step 8: Cluster-level summary
  cluster_summary <- summary_df |>
    dplyr::inner_join(ranking, by = treatment) |>
    dplyr::inner_join(cluster_table, by = treatment)
  
  # Create lightweight profiles table
  profiles_df <- tibble::tibble(
    !!treatment := cluster_table[[treatment]],
    profile = cluster_table$cluster
  )
  
  # Step 9: Final classification table
  # Join profile, mean_rank, and functional metrics
  class_cols <- c(treatment, "profile", "mean_rank", available_metrics)
  
  classification_df <- profiles_df |>
    dplyr::inner_join(ranking |> dplyr::select(dplyr::all_of(c(treatment, "mean_rank"))), by = treatment) |>
    dplyr::inner_join(summary_df |> dplyr::select(dplyr::all_of(c(treatment, available_metrics))), by = treatment) |>
    dplyr::arrange(.data[["mean_rank"]])
  
  # Return object
  res <- structure(
    list(
      call = match.call(),
      reference = reference,
      contrast = contrast,
      dsp_curves = dsp_curves,
      distances = distances,
      hclust = hc,
      k = final_k,
      silhouette_avg = sil_avg,
      silhouette = sil_obj,
      classification = classification_df,
      clusters = cluster_table,
      profiles = profiles_df,
      cluster_palette = cluster_palette,
      summary = summary_df,
      ranking = ranking,
      cluster_summary = cluster_summary,
      parameters = list(
        time = time,
        response = response,
        treatment = treatment,
        environment = environment,
        by_environment = by_environment,
        env_ref = env_ref,
        env_smooth = env_smooth,
        ge_term = ge_term,
        k_ge = k_ge,
        threshold = threshold,
        metrics = metrics,
        dist_method = dist_method,
        hclust_method = hclust_method,
        k = k,
        cut_height = cut_height,
        rank_metrics = ranked_metrics,
        rank_higher = rank_spec$higher,
        block = block,
        plot_id = plot_id,
        curve_model = curve_model,
        persistence_rule = persistence_rule,
        conf_level = if (curve_model == "plot") conf_level,
        severity_scale = conventional$severity_scale,
        contrast_type = contrast$contrast_type[1]
      ),
      conventional = conventional[c("plot_data", "scalar", "treatments")],
      inference = conventional$inference
    ),
    class = "functional_suppression_profiles"
  )
  res$summary_table <- .dsp_table(res, "efficacy", "audpc", .dsp_resolve_source(res, NULL))
  invisible(res)
}

# Arguments of curve_model = "plot", checked before any model is fitted
.dsp_check_plot_model <- function(dots, block, plot_id, environment, by_environment,
                                  conf_level, n_draws) {
  if (is.null(block) && is.null(plot_id)) {
    stop("`curve_model = \"plot\"` needs `block` or `plot_id` to identify the plots.", call. = FALSE)
  }
  if (!is.null(environment) && !isTRUE(by_environment)) {
    stop("`curve_model = \"plot\"` analyses one trial at a time; use `by_environment = TRUE` ",
         "with several environments.", call. = FALSE)
  }
  nm <- names(dots)
  bad <- if (is.null(nm)) rep("unnamed", length(dots)) else
    ifelse(nm == "", "unnamed", nm)[!nm %in% c("k_smooth", "grid_n")]
  if (length(bad) > 0) {
    stop("Argument(s) not used by `curve_model = \"plot\"`: ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  }
  one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!one(n_draws) || n_draws < 100) {
    stop("`n_draws` must be a single number of at least 100.", call. = FALSE)
  }
}
