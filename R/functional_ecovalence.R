#' Functional ecovalence from fitted functional disease curves
#'
#' Computes a functional analogue of Wricke's ecovalence for each treatment
#' (genotype) from the genotype-by-environment curves of a
#' \code{\link{functional_curves}} fit. At each time point, the G x E curves are
#' decomposed into additive genotype and environment effects plus an
#' interaction residual; the squared interaction is integrated over time and
#' summed (or averaged) over the environments in which the genotype was
#' observed.
#'
#' Ecovalence measures how much a genotype contributes to the G x E
#' interaction, that is, how much its curves depart from what the genotype and
#' environment main effects predict. It complements
#' \code{\link{functional_instability}}: nFI measures how much a genotype's curves vary
#' around its own mean curve (static stability, which includes the genotype's
#' response to the common environment effect), while ecovalence measures
#' dynamic stability (consistency with the average environmental response).
#'
#' @param x An object returned by \code{\link{functional_curves}}, fitted with an
#'   \code{environment} and, for meaningful results, a genotype-by-environment term
#'   (\code{ge_term = "smooth"} or \code{"intercept"}).
#' @param scale Scale on which the interaction is computed: \code{"link"}
#'   (default; the logit scale for the usual binomial-type families) or
#'   \code{"response"} (disease severity scale).
#' @param method How the additive genotype and environment effects are estimated
#'   at each time point: \code{"lm"} (default) fits \code{y ~ geno + env} by least
#'   squares, which handles genotypes missing from some environments;
#'   \code{"means"} uses simple genotype and environment means (double centring),
#'   as in the classical formula. Both give the same result when every genotype is
#'   observed in every environment.
#' @param n_time Number of points in the prediction grid over the time domain.
#' @param return_curves Logical. If \code{TRUE}, the G x E curves with their
#'   interaction residuals and the per-environment contributions are also returned.
#' @param ... Additional arguments (currently unused).
#'
#' @return If \code{return_curves = FALSE}, a tibble with one row per treatment,
#'   ordered by increasing ecovalence, with columns:
#'   \describe{
#'     \item{(treatment)}{Treatment or genotype identifier, named as in the fit.}
#'     \item{n_env}{Number of environments in which the treatment was observed.}
#'     \item{W}{Functional ecovalence: integrated squared interaction summed over
#'       environments (analogue of Wricke's \eqn{W_i}).}
#'     \item{W_mean}{\code{W / n_env}, the mean over environments; use it to
#'       compare treatments observed in different numbers of environments.}
#'     \item{W_share}{Share of the total G x E sum of squares due to the
#'       treatment, \code{W / sum(W)}.}
#'   }
#'   If \code{return_curves = TRUE}, a list with elements \code{metrics} (the
#'   tibble above), \code{curves} (G x E curves with columns for treatment,
#'   environment and time, \code{mu}, \code{eta} and the interaction residual
#'   \code{r} on the chosen scale) and \code{by_env} (integrated squared
#'   interaction \code{W_ge} for each treatment x environment curve).
#'
#' @details
#' Let \eqn{y_{ge}(t)} be the predicted curve of genotype \eqn{g} in environment
#' \eqn{e} on the chosen scale. At each \eqn{t}, the additive model
#' \eqn{y_{ge}(t) = \mu(t) + a_g(t) + b_e(t) + r_{ge}(t)} is fitted to all G x E
#' curves, and
#'
#' \deqn{W_g = \sum_{e=1}^{E_g} \int_T r_{ge}(t)^2 \, dt.}
#'
#' With \code{method = "means"},
#' \eqn{r_{ge}(t) = y_{ge}(t) - \bar y_{g\cdot}(t) - \bar y_{\cdot e}(t) + \bar y_{\cdot\cdot}(t)}.
#' Integration uses the trapezoidal rule on a regular grid over the observed
#' time domain. The G x E curves are the same as those used by
#' \code{\link{functional_instability}}.
#'
#' The link scale is recommended: on the response scale, interaction is inflated
#' for genotypes with intermediate disease levels and shrunk near 0 and 1. If the
#' model has no G x E term, every genotype shares the same environment effect on
#' the link scale, so link-scale ecovalence is essentially zero and a warning is
#' given.
#'
#' @references
#' Wricke, G. (1962). Uber eine Methode zur Erfassung der okologischen
#' Streubreite in Feldversuchen. Zeitschrift fur Pflanzenzuchtung 47, 92-96.
#'
#' @seealso \code{\link{functional_instability}}, \code{\link{functional_pca}}
#'   (with \code{level = "interaction"})
#'
#' @examples
#' \dontrun{
#' m1 <- functional_curves(
#'   data = dat_ready, time = "time", response = "y",
#'   treatment = "geno", environment = "env",
#'   env_smooth = TRUE, ge_term = "smooth"
#' )
#' eco <- functional_ecovalence(m1)
#' eco
#'
#' # Combine with normalized functional instability
#' fi <- functional_instability(m1)
#' dplyr::left_join(fi, eco, by = "geno")
#' }
#'
#' @export
functional_ecovalence <- function(x, ...) {
  UseMethod("functional_ecovalence")
}

#' @export
functional_ecovalence.default <- function(x, ...) {
  stop("`x` must be a `functional_curves()` object.", call. = FALSE)
}

#' @export
#' @rdname functional_ecovalence
functional_ecovalence.functional_curves <- function(x,
                                                    scale = c("link", "response"),
                                                    method = c("lm", "means"),
                                                    n_time = 200,
                                                    return_curves = FALSE,
                                                    ...) {
  scale <- match.arg(scale)
  method <- match.arg(method)

  if (is.null(x$gam) || is.null(x$observed_data)) {
    stop("`x` must be a valid `functional_curves()` object containing `gam` and `observed_data`.",
         call. = FALSE)
  }
  if (is.null(x$vars$environment)) {
    stop("`functional_ecovalence()` needs a `functional_curves()` fit with an `environment`.",
         call. = FALSE)
  }
  if (!.fc_has_ge(x)) {
    warning("The fitted model has no genotype-by-environment term, so treatments share the ",
            "same environment effects on the link scale and ecovalence is close to zero. ",
            "Refit `functional_curves()` with `ge_term = \"smooth\"` (and usually `env_smooth = TRUE`).",
            call. = FALSE)
  }

  curves <- .fc_ge_curves(x, n_time = n_time)
  if (length(unique(curves$geno)) < 2 || length(unique(curves$env)) < 2) {
    stop("Ecovalence needs at least two treatments and two environments.", call. = FALSE)
  }
  curves <- .fc_ge_interaction(curves, scale = scale, method = method)

  by_env <- curves |>
    dplyr::group_by(.data$geno, .data$env) |>
    dplyr::summarise(W_ge = .fc_trapz(.data$time, .data$r^2), .groups = "drop")

  out <- by_env |>
    dplyr::group_by(.data$geno) |>
    dplyr::summarise(
      n_env = dplyr::n(),
      W = sum(.data$W_ge, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      W_mean = .data$W / .data$n_env,
      W_share = .data$W / sum(.data$W)
    ) |>
    dplyr::arrange(.data$W)

  trt_col <- x$vars$treatment
  env_col <- x$vars$environment
  time_col <- x$vars$time
  out$geno <- as.character(out$geno)
  names(out)[names(out) == "geno"] <- trt_col
  attr(out, "scale") <- scale
  attr(out, "method") <- method

  if (!return_curves) return(out)

  rename_std <- function(d) {
    names(d)[names(d) == "geno"] <- trt_col
    names(d)[names(d) == "env"] <- env_col
    names(d)[names(d) == "time"] <- time_col
    d
  }
  list(metrics = out, curves = rename_std(curves), by_env = rename_std(by_env))
}
