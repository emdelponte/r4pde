#' Graphical summary of functional suppression profiles
#'
#' @description
#' Draws a table with one row per treatment that combines conventional control
#' results (control efficacy and AUDPC, with statistical letters when they are
#' available) with a miniature suppression profile and the functional
#' descriptors. The same figure is returned by `plot(x, type = "summary")`. The
#' numbers are those of [summary_dsp_table()].
#'
#' @inheritParams summary_dsp_table
#' @param show_control Logical; show the control efficacy column. The reference
#'   treatment is always drawn, as the last row.
#' @param show_letters `"auto"` (default) shows letters when the object holds
#'   valid inference for the displayed outcome; `TRUE` does the same and reports
#'   when there is none; `FALSE` hides them. No model is fitted here: see
#'   `inference` and `comparisons` in [functional_suppression_profiles()].
#' @param show_sparkline Logical; show the miniature suppression profiles.
#' @param show_centroid,show_maximum,show_persistence,show_mean_rank,show_protected_area,show_final_severity,show_profile,show_time_maximum
#'   Logical; show the corresponding column. With
#'   `efficacy_basis = "final_severity"` the final severity replaces the AUDPC
#'   column.
#' @param persistence_as `"time"` (default, time units of the data) or
#'   `"percent"` of the observation period.
#' @param color_by `"none"` (default) or `"profile"`, which colours the curves by
#'   functional suppression profile, with the palette of the other plots, and
#'   shows the profile column.
#' @param digits Number of decimals of percentages, severities, AUDPC and
#'   maximum suppression. Persistence, centroid and mean rank use at most one.
#'   Two more are used for severities given as proportions.
#' @param time_unit Name of the time unit, used in the headings.
#' @param colors Optional named vector that replaces some of the colours: `text`,
#'   `secondary`, `accent`, `fill`, `separator`, `negative` and
#'   `negative_fill`.
#' @param base_size Font size of the table, in points.
#' @param family Font family.
#' @param width Target figure width, in inches. Text has a fixed size, so the
#'   columns are laid out for this width; a wider layout is used when the
#'   content needs it.
#' @param label_width Number of characters at which long treatment names wrap.
#' @param title,subtitle Optional title and subtitle.
#' @param caption `"auto"` (default) writes a caption with the definitions, the
#'   source of the curves and the statistical method. `NULL` removes the
#'   caption, for example when this information goes in the figure legend of a
#'   manuscript; the automatic text stays available in the attribute
#'   `"caption"`. Any other string is used as the caption.
#' @param reference_label Label of the reference row. By default a reference
#'   named `"Control"` is shown as `"Untreated"`, to avoid confusion with
#'   disease control, and any other reference keeps its name. The label is used
#'   only in the figure, not in the numerical table.
#' @param ... Not used; an unknown argument is an error.
#'
#' @details
#' All miniature profiles share one time scale and one suppression scale, so
#' their heights can be compared. The solid grey line is zero suppression and
#' the dotted line the persistence threshold. Negative suppression (more
#' disease than in the reference) is drawn below zero in a contrasting colour.
#'
#' The curves and the functional columns always come from the same
#' `curve_source`, named in the caption. The fitted curves cannot be negative,
#' because [functional_curves()] models suppression as a proportion; the
#' caption says so when negative contrasts were observed. The curves of
#' `curve_model = "plot"` have no such bound.
#'
#' A persistence followed by `+` is limited by the observation period:
#' suppression was still above the threshold at the last assessment.
#' Persistence describes the epidemic in the treated plots relative to the
#' reference for the chosen threshold; it is not the residual activity of a
#' fungicide.
#'
#' The letters come from comparisons of AUDPC or final severity. Mean rank and
#' functional profiles are descriptive and carry no statistical test.
#'
#' The figure is a `ggplot` object made of vector elements. Its recommended
#' size, which grows with the number of treatments, is stored in the attribute
#' `"figure_size"` (inches).
#'
#' @return A `ggplot` object with the attributes `"figure_size"` (width and
#'   height in inches), `"summary_table"` (the table drawn) and `"caption"` (the
#'   automatic caption, as one string).
#' @seealso [summary_dsp_table()], [functional_suppression_profiles()]
#' @examples
#' \donttest{
#' sim <- simulate_dsp_data(
#'   scenario = "multiple_applications",
#'   application_times = c(0, 14, 28, 42, 56, 70, 84, 98),
#'   times = c(seq(0, 98, by = 14), 105, 112, 119),
#'   n_rep = 4, noise_sd = 2, return_truth = TRUE, seed = 123
#' )
#' has_pkgs <- requireNamespace("emmeans", quietly = TRUE) &&
#'   requireNamespace("multcompView", quietly = TRUE)
#' fsp <- functional_suppression_profiles(
#'   data = sim$data, reference = "Control", block = "rep", plot_id = "plot_id",
#'   threshold = 5, inference = if (has_pkgs) "tukey" else "none"
#' )
#' p <- plot(fsp, type = "summary")
#' p
#' plot(fsp, type = "summary", show_centroid = TRUE, curve_source = "smoothed")
#'
#' # Save at the recommended size
#' size <- attr(p, "figure_size")
#' ggplot2::ggsave(file.path(tempdir(), "summary.pdf"), p,
#'                 width = size[["width"]], height = size[["height"]])
#' }
#' @export
plot_dsp_summary <- function(
    object,
    order_by = "efficacy",
    efficacy_basis = c("audpc", "final_severity"),
    show_control = TRUE,
    show_letters = "auto",
    show_sparkline = TRUE,
    show_centroid = FALSE,
    show_maximum = TRUE,
    show_time_maximum = FALSE,
    show_persistence = TRUE,
    show_mean_rank = FALSE,
    show_protected_area = FALSE,
    show_final_severity = FALSE,
    show_profile = FALSE,
    curve_source = NULL,
    persistence_as = c("time", "percent"),
    color_by = c("none", "profile"),
    digits = 1,
    time_unit = "days",
    colors = NULL,
    base_size = 10.5,
    family = "",
    width = 11,
    label_width = 28,
    title = NULL,
    subtitle = NULL,
    caption = "auto",
    reference_label = NULL,
    environment = NULL,
    ...
) {
  extra <- list(...)
  if (length(extra) > 0) {
    nm <- names(extra)
    stop("Unknown argument(s) in plot_dsp_summary(): ",
         paste(if (is.null(nm)) "unnamed" else ifelse(nm == "", "unnamed", nm), collapse = ", "),
         ".", call. = FALSE)
  }
  x <- .dsp_pick_environment(object, environment)
  .dsp_check_object(x)
  order_by <- match.arg(order_by, .dsp_order_choices)
  efficacy_basis <- match.arg(efficacy_basis)
  persistence_as <- match.arg(persistence_as)
  color_by <- match.arg(color_by)
  curve_source <- .dsp_resolve_source(x, curve_source)
  if (!(isTRUE(show_letters) || isFALSE(show_letters) || identical(show_letters, "auto"))) {
    stop("`show_letters` must be \"auto\", TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(digits) || length(digits) != 1L || is.na(digits) || digits < 0) {
    stop("`digits` must be a non-negative number.", call. = FALSE)
  }
  pal <- c(text = "#17364A", secondary = "#496375", accent = "#087C72",
           fill = "#D2EFEA", separator = "#DCE6EC",
           negative = "#A8491F", negative_fill = "#F4DCCF")
  if (!is.null(colors)) {
    if (is.null(names(colors)) || !all(names(colors) %in% names(pal))) {
      stop("`colors` must be named with some of: ", paste(names(pal), collapse = ", "), ".",
           call. = FALSE)
    }
    pal[names(colors)] <- unlist(colors)
  }
  if (color_by == "profile") show_profile <- TRUE
  if (is.null(reference_label)) {
    reference_label <- if (tolower(x$reference) == "control" &&
                           !"untreated" %in% tolower(x$conventional$treatments)) {
      "Untreated"
    } else x$reference
  }
  if (!is.character(reference_label) || length(reference_label) != 1L || is.na(reference_label)) {
    stop("`reference_label` must be a single string.", call. = FALSE)
  }

  tab <- .dsp_table(x, order_by, efficacy_basis, curve_source)
  src <- .dsp_source(x, curve_source)$curves
  inf <- x$inference$outcomes[[efficacy_basis]]
  letters_on <- !isFALSE(show_letters) && isTRUE(inf$available)
  if (isTRUE(show_letters) && !letters_on) {
    message("No statistical letters are shown: ", inf$reason, ".")
  }

  # ---- cell text ----
  p <- x$parameters
  percent <- identical(p$severity_scale, "percent")
  relative <- identical(p$contrast_type, "relative")
  pp <- if (relative) "proportion of reference" else if (percent) "pp" else "proportion"
  d_sev <- if (percent) digits else digits + 2
  d_dsp <- if (percent && !relative) digits else digits + 2
  d1 <- min(digits, 1)
  n <- nrow(tab)
  ref <- tab$reference
  span <- range(src$time)
  num <- function(v, d) {
    out <- rep("\u2014", n)
    ok <- is.finite(v)
    out[ok] <- formatC(v[ok], format = "f", digits = d)
    sub("^-(0(\\.0*)?)$", "\\1", out)
  }
  # whole days when every value is whole
  time_num <- function(v) num(v, if (all(abs(v - round(v)) < 1e-6, na.rm = TRUE)) 0 else d1)
  thr <- format(p$threshold)
  unit_area <- paste0(if (percent && !relative) "pp" else pp, "\u00b7", time_unit)

  cols <- list()
  add <- function(id, head, sub, text, suffix = NULL, bold = FALSE, secondary = FALSE,
                  align = "right", suffix_colour = pal[["text"]], space = 0.07) {
    cols[[id]] <<- list(head = head, sub = sub, text = unname(text), suffix = suffix, bold = bold,
                        colour = if (secondary) pal[["secondary"]] else pal[["text"]],
                        align = align, suffix_colour = suffix_colour, space = space)
  }
  add("treatment", "Treatment", "",
      vapply(ifelse(ref, reference_label, tab$treatment), function(z) paste(strwrap(z, label_width), collapse = "\n"), ""),
      bold = TRUE, align = "left")
  if (show_control) {
    eff <- num(tab$efficacy, digits)
    eff[ref] <- "Ref."
    add("efficacy", "Efficacy (%)",
        if (efficacy_basis == "audpc") "from AUDPC" else "from final severity", eff, bold = TRUE)
  }
  lets <- if (letters_on) tab$statistical_letters
  col_audpc <- function(l) add("audpc", "AUDPC",
    if (percent) paste0("%\u00b7", time_unit) else paste0("proportion\u00b7", time_unit),
    num(tab$audpc, d_sev), suffix = l)
  col_final <- function(l) add("final_severity", "Final severity", if (percent) "(%)" else "(proportion)",
                               num(tab$final_severity, d_sev), suffix = l)
  if (efficacy_basis == "audpc") {
    col_audpc(lets)
    if (show_final_severity) col_final(NULL)
  } else col_final(lets)
  if (show_sparkline) {
    add("sparkline", "Suppression profile",
        sprintf("%s to %s %s", format(span[1]), format(span[2]), time_unit),
        ifelse(ref | !tab$treatment %in% src$treatment, "\u2014", ""), align = "center")
  }
  if (show_maximum) add("max_suppression", "Max. suppression", paste0("(", pp, ")"),
                        num(tab$max_suppression, d_dsp))
  if (show_time_maximum) add("time_max_suppression", "Time of max.", paste0("(", time_unit, ")"),
                             time_num(tab$time_max_suppression))
  limited <- tab$persistence_limited %in% TRUE & is.finite(tab$persistence)
  if (show_persistence) {
    # the sign is set against the number, as in 77+, and the digits stay aligned
    plus_space <- -0.006
    thr_lab <- paste(thr, if (relative || !percent) "" else "pp")
    if (persistence_as == "time") {
      add("persistence", "Persistence", trimws(paste(time_unit, "above", thr_lab)),
          time_num(tab$persistence), suffix = ifelse(limited, "+", ""),
          space = plus_space)
    } else {
      add("persistence", "Persistence", trimws(paste("% of period above", thr_lab)),
          num(100 * tab$persistence / diff(span), d1), suffix = ifelse(limited, "+", ""),
          space = plus_space)
    }
  }
  if (show_centroid) add("centroid", "Centroid", paste0("(", time_unit, ")"), num(tab$centroid, d1))
  if (show_protected_area) add("protected_area", "Protected area", paste0("(", unit_area, ")"),
                               num(tab$protected_area, d_dsp))
  if (show_mean_rank) add("mean_rank", "Mean rank", "(descriptive)", num(tab$mean_rank, d1))
  if (show_profile) {
    pr <- as.character(tab$profile)
    pr[is.na(pr)] <- "\u2014"
    add("profile", "Profile", "(functional)", sub("^Profile ", "", pr), align = "center")
  }

  # ---- layout in inches ----
  small <- base_size * 0.82
  w_in <- function(s, size, face) .dsp_text_width(s, size, face)
  gap <- 0.30
  num_w <- vapply(cols, function(k) w_in(k$text, base_size, if (k$bold) "bold" else "plain"), 0)
  suf_w <- vapply(cols, function(k) if (is.null(k$suffix)) 0 else
    k$space + w_in(k$suffix, base_size, "plain"), 0)
  head_w <- vapply(cols, function(k) max(w_in(k$head, base_size * 0.9, "bold"),
                                         w_in(k$sub, small, "plain")), 0)
  # headings are right-aligned with the numbers, so a suffix extends to the right
  col_w <- ifelse(vapply(cols, function(k) k$align == "right", NA),
                  pmax(num_w, head_w) + suf_w, pmax(num_w, head_w))
  ids <- names(cols)
  if ("sparkline" %in% ids) col_w[["sparkline"]] <- max(col_w[["sparkline"]], 1.7)
  slack <- width - 0.3 - sum(col_w) - gap * (length(cols) - 1)
  if (slack > 0) {
    if ("sparkline" %in% ids) {
      grow <- min(slack * 0.45, 1.5)
      col_w[["sparkline"]] <- col_w[["sparkline"]] + grow
      slack <- slack - grow
    }
    gap <- min(gap + slack / max(1, length(cols) - 1), 0.75)
  }
  left <- stats::setNames(cumsum(c(0, utils::head(col_w + gap, -1))), ids)
  right <- left + col_w
  total <- max(right)
  anchor <- ifelse(vapply(cols, function(k) k$align == "right", NA), right - suf_w,
                   ifelse(vapply(cols, function(k) k$align == "left", NA), left, (left + right) / 2))
  hjust <- c(right = 1, left = 0, center = 0.5)[vapply(cols, `[[`, "", "align")]
  anchor <- unname(anchor)
  hjust <- unname(hjust)

  # wrapped names get taller rows; the profiles keep the height of a single row
  row_h <- if (n <= 9) 0.52 else if (n <= 13) 0.45 else 0.38
  lines <- lengths(strsplit(cols$treatment$text, "\n", fixed = TRUE))
  heights <- pmax(row_h, lines * base_size * 1.15 / 72 + 0.14)
  head_h <- 2 * base_size * 1.25 / 72 + 0.14
  panel_h <- head_h + sum(heights)
  y_mid <- panel_h - head_h - cumsum(heights) + heights / 2

  # ---- text layers ----
  cell <- do.call(rbind, lapply(seq_along(cols), function(j) {
    k <- cols[[j]]
    body <- data.frame(x = anchor[j], y = y_mid, label = k$text, hjust = hjust[j],
                       face = if (k$bold) "bold" else "plain", colour = k$colour,
                       size = base_size, column = ids[j], row = seq_len(n),
                       part = "value", stringsAsFactors = FALSE)
    suf <- if (!is.null(k$suffix)) {
      data.frame(x = anchor[j] + k$space, y = y_mid, label = k$suffix, hjust = 0, face = "plain",
                 colour = k$suffix_colour, size = base_size, column = ids[j], row = seq_len(n),
                 part = "suffix", stringsAsFactors = FALSE)
    }
    heads <- data.frame(x = anchor[j], y = panel_h - c(0.62, 1.82) * base_size * 1.25 / 72,
                        label = c(k$head, k$sub), hjust = hjust[j], face = c("bold", "plain"),
                        colour = unname(pal[c("text", "secondary")]), size = c(base_size * 0.9, small),
                        column = ids[j], row = 0L, part = "heading", stringsAsFactors = FALSE)
    rbind(body, suf, heads)
  }))
  is_eff <- cell$column == "efficacy" & cell$part == "value"
  cell$colour[is_eff] <- ifelse(is.finite(tab$efficacy), pal[["accent"]], pal[["secondary"]])
  cell <- cell[!is.na(cell$label) & cell$label != "", , drop = FALSE]
  # em dashes are drawn as segments: pdf() has no such character in its default
  # encoding
  is_dash <- cell$part == "value" & cell$label == "\u2014"
  cell$part[is_dash] <- "dash"
  dash <- cell[is_dash, , drop = FALSE]
  dash$x <- dash$x - dash$hjust * base_size / 72
  dash$xend <- dash$x + base_size / 72

  rules <- data.frame(y = panel_h - head_h - c(0, cumsum(heights)))
  g <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = rules[-1, , drop = FALSE],
                          ggplot2::aes(x = 0, xend = total, y = .data$y, yend = .data$y),
                          colour = pal[["separator"]], linewidth = 0.3) +
    ggplot2::geom_segment(data = rules[1, , drop = FALSE],
                          ggplot2::aes(x = 0, xend = total, y = .data$y, yend = .data$y),
                          colour = pal[["secondary"]], linewidth = 0.4)

  if (nrow(dash) > 0) {
    g <- g + ggplot2::geom_segment(data = dash, ggplot2::aes(x = .data$x, xend = .data$xend,
                                                             y = .data$y, yend = .data$y),
                                   colour = pal[["secondary"]], linewidth = 0.35)
  }

  # ---- miniature profiles ----
  spark <- NULL
  if (show_sparkline) {
    spark <- src[src$treatment %in% tab$treatment[!ref], , drop = FALSE]
    spark$row <- match(spark$treatment, tab$treatment)
    lim <- range(c(0, p$threshold, spark$dsp))
    box <- row_h * 0.78
    x0 <- left[["sparkline"]]
    sx <- function(t) x0 + (t - span[1]) / diff(span) * col_w[["sparkline"]]
    sy <- function(v, row) y_mid[row] - box / 2 + (v - lim[1]) / diff(lim) * box
    spark$x <- sx(spark$time)
    spark$y <- sy(spark$dsp, spark$row)
    spark$profile <- as.character(tab$profile)[spark$row]
    rows <- sort(unique(spark$row))
    base <- data.frame(row = rows, x = x0, xend = right[["sparkline"]],
                       zero = sy(0, rows), thr = sy(p$threshold, rows))
    area <- do.call(rbind, lapply(rows, function(r) {
      z <- spark[spark$row == r, , drop = FALSE]
      .dsp_area(z$time, z$dsp, r, z$profile[1])
    }))
    area$x <- sx(area$time)
    area$y <- sy(area$dsp, area$row)
    area$fill <- ifelse(area$sign == "negative", pal[["negative_fill"]], pal[["fill"]])
    spark$colour <- pal[["accent"]]
    if (color_by == "profile") {
      spark$colour <- unname(x$cluster_palette[spark$profile])
      pos <- area$sign == "positive"
      area$fill[pos] <- .dsp_tint(unname(x$cluster_palette[area$profile[pos]]))
    }
    # the part of the trajectory below zero is redrawn in the contrasting colour
    neg <- area[area$sign == "negative" & area$edge == "curve", , drop = FALSE]
    g <- g +
      ggplot2::geom_polygon(data = area, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$fill,
                                                      group = .data$id), colour = NA) +
      ggplot2::geom_segment(data = base, ggplot2::aes(x = .data$x, xend = .data$xend,
                                                      y = .data$zero, yend = .data$zero),
                            colour = "#8FA3AF", linewidth = 0.25) +
      ggplot2::geom_segment(data = base, ggplot2::aes(x = .data$x, xend = .data$xend,
                                                      y = .data$thr, yend = .data$thr),
                            colour = pal[["secondary"]], linewidth = 0.3, linetype = "dotted") +
      ggplot2::geom_path(data = spark, ggplot2::aes(x = .data$x, y = .data$y, group = .data$row,
                                                    colour = .data$colour), linewidth = 0.55,
                         lineend = "round", linejoin = "round")
    if (nrow(neg) > 0) {
      g <- g + ggplot2::geom_path(data = neg, ggplot2::aes(x = .data$x, y = .data$y,
                                                           group = .data$id),
                                  colour = pal[["negative"]], linewidth = 0.6)
    }
  }

  # ---- caption ----
  auto_caption <- .dsp_caption(x, tab, reference_label, efficacy_basis, curve_source, letters_on, show_control,
                               show_sparkline, show_persistence && any(limited),
                               show_centroid || order_by == "centroid",
                               show_mean_rank || order_by == "mean_rank", show_profile,
                               if (show_sparkline) lim, pp, time_unit)
  if (identical(caption, "auto")) caption <- auto_caption
  wrap <- function(s, size) {
    if (is.null(s) || identical(s, "")) return(NULL)
    chars <- floor(total / (.dsp_text_width("The quick brown fox jumps over the lazy dog.", size, "plain") / 44))
    paste(vapply(strsplit(s, "\n", fixed = TRUE)[[1]],
                 function(z) paste(strwrap(z, chars), collapse = "\n"), ""), collapse = "\n")
  }
  caption <- wrap(caption, small)
  title <- wrap(title, base_size * 1.25)
  subtitle <- wrap(subtitle, base_size)
  n_lines <- function(s) if (is.null(s)) 0 else length(strsplit(s, "\n", fixed = TRUE)[[1]])
  height <- panel_h + 0.3 +
    n_lines(caption) * small * 1.25 / 72 + (if (is.null(caption)) 0 else 0.12) +
    n_lines(title) * base_size * 1.25 * 1.25 / 72 + n_lines(subtitle) * base_size * 1.25 / 72 +
    (if (is.null(title) && is.null(subtitle)) 0 else 0.15)

  g <- g +
    ggplot2::geom_text(data = cell[!is_dash, , drop = FALSE], ggplot2::aes(
      x = .data$x, y = .data$y, label = .data$label, hjust = .data$hjust,
      fontface = .data$face, colour = .data$colour, size = .data$size / ggplot2::.pt),
      family = family, lineheight = 0.95) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::coord_cartesian(xlim = c(0, total), ylim = c(0, panel_h), expand = FALSE, clip = "off") +
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption) +
    ggplot2::theme_void(base_size = base_size, base_family = family) +
    ggplot2::theme(
      legend.position = "none",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(0.15, 0.15, 0.15, 0.15, "in"),
      plot.title = ggplot2::element_text(colour = pal[["text"]], face = "bold", hjust = 0,
                                         size = base_size * 1.25, lineheight = 1.1),
      plot.subtitle = ggplot2::element_text(colour = pal[["secondary"]], hjust = 0, size = base_size,
                                            lineheight = 1.1,
                                            margin = ggplot2::margin(t = 3, b = 6)),
      plot.caption = ggplot2::element_text(colour = pal[["secondary"]], hjust = 0, size = small,
                                           lineheight = 1.1, margin = ggplot2::margin(t = 8))
    )
  attr(g, "figure_size") <- c(width = round(total + 0.3, 2), height = round(height, 2))
  attr(g, "summary_table") <- tab
  attr(g, "caption") <- auto_caption
  attr(g, "dsp_layout") <- list(cells = cell, sparklines = spark, left = left, right = right,
                            limits = if (show_sparkline) lim)
  g
}

# Width in inches of the widest line of `s`, measured on a null PDF device
.dsp_text_width <- function(s, size, face) {
  s <- unlist(strsplit(s[!is.na(s)], "\n", fixed = TRUE))
  s <- s[nzchar(s)]
  if (length(s) == 0) return(0)
  # characters outside the encoding of pdf() are measured as wide letters
  s <- gsub("[^ -~\u00a0-\u00ff]", "m", s)
  cur <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (cur > 1) grDevices::dev.set(cur)
  })
  gp <- grid::gpar(fontsize = size, fontface = face)
  # one grob per string: a grob with several labels at one position reports the
  # width of the first only
  w <- vapply(unique(s), function(z) grid::convertWidth(
    grid::grobWidth(grid::textGrob(z, gp = gp)), "in", valueOnly = TRUE), 0)
  # allowance for default fonts wider than Helvetica, such as DejaVu Sans
  1.18 * max(w)
}

# Polygons between a trajectory and zero, split where it crosses zero
.dsp_area <- function(t, y, row, profile) {
  if (length(t) < 2) return(NULL)
  i <- which(y[-1] * y[-length(y)] < 0)
  tc <- t[i] + (0 - y[i]) * (t[i + 1] - t[i]) / (y[i + 1] - y[i])
  o <- order(c(t, tc))
  t <- c(t, tc)[o]
  y <- c(y, rep(0, length(tc)))[o]
  # consecutive intervals with the same sign form one polygon
  s <- sign(y[-1] + y[-length(y)])
  run <- cumsum(c(TRUE, s[-1] != s[-length(s)]))
  out <- lapply(unique(run), function(r) {
    k <- which(run == r)
    if (s[k[1]] == 0) return(NULL)
    idx <- c(k, max(k) + 1)
    data.frame(time = c(t[idx], t[max(idx)], t[min(idx)]), dsp = c(y[idx], 0, 0),
               edge = rep(c("curve", "base"), c(length(idx), 2)),
               sign = if (s[k[1]] > 0) "positive" else "negative",
               id = paste(row, r), row = row, profile = profile, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

.dsp_tint <- function(col, amount = 0.78) {
  m <- grDevices::col2rgb(col)
  grDevices::rgb(t(m + (255 - m) * amount), maxColorValue = 255)
}

.dsp_caption <- function(x, tab, reference_label, basis, curve_source, letters_on, show_control, show_sparkline,
                         limited, centroid, rank, profile, lim, pp, time_unit) {
  p <- x$parameters
  what <- if (basis == "audpc") "AUDPC" else "final severity"
  out <- character()
  if (show_control) out <- c(out, sprintf(
    "Efficacy is the percentage reduction of %s relative to %s.", what, reference_label))
  if (letters_on) {
    inf <- x$inference
    a <- format(inf$alpha)
    if (inf$method == "tukey") {
      n <- range(inf$outcomes[[basis]]$n)
      out <- c(out, sprintf(
        "Treatments sharing a letter showed no statistically detected difference in %s (Tukey-adjusted comparisons, alpha = %s; %s, %s plots per treatment).",
        what, a, if (inf$design == "rcbd") "randomized complete blocks" else "completely randomized design",
        paste(unique(n), collapse = " to ")))
    } else {
      out <- c(out, sprintf(
        "Means of %s and letters come from external comparisons supplied by the user; treatments sharing a letter showed no statistically detected difference.", what))
    }
  }
  curves <- if (curve_source == "observed") {
    "treatment mean contrasts at the assessment times (observed)"
  } else if (.dsp_is_plot_model(x)) {
    "difference between the curves of the reference and of each treatment, from a GAM of plot severities"
  } else "fitted suppression curves (smoothed)"
  if (show_sparkline) {
    out <- c(out, sprintf(
      "Profiles and functional descriptors: %s, on common scales (suppression from %s to %s%s). Dotted line: %s%s threshold.",
      curves, format(signif(lim[1], 2)), format(signif(lim[2], 3)),
      if (pp == "pp") " pp" else "", format(p$threshold), if (pp == "pp") " pp" else ""))
  } else {
    out <- c(out, sprintf("Functional descriptors: %s.", curves))
  }
  if (curve_source == "smoothed" && !.dsp_is_plot_model(x) && any(x$contrast$DSP < 0, na.rm = TRUE)) {
    out <- c(out, "Fitted curves are bounded at zero, although some observed contrasts were negative.")
  }
  if (curve_source == "observed" && identical(p$persistence_rule, "linear")) {
    out <- c(out, "Persistence includes the part above the threshold of the intervals that cross it (linear interpolation).")
  }
  if (limited) out <- c(out, paste(
    "A plus sign (+) after persistence: suppression was still above the threshold at the last",
    "assessment, so persistence is limited by the observation period."))
  if (centroid) out <- c(out, paste0(
    "Centroid: mean time of positive suppression, weighted by its magnitude",
    if (anyNA(tab$centroid[!tab$reference])) {
      if (.dsp_is_plot_model(x)) "; not given when suppression does not exceed the threshold" else
        "; not given without suppression"
    }, "."))
  if (rank && length(p$rank_metrics) > 0) {
    lab <- gsub("_", " ", p$rank_metrics)
    lab <- paste0(lab, ifelse(p$rank_higher[p$rank_metrics], "", " (lower is better)"))
    out <- c(out, sprintf("Mean rank is a descriptive average of the ranks of %s (1 = best), not a statistical test.",
                          paste(lab, collapse = ", ")))
  }
  if (profile) out <- c(out, "Functional profiles group curves of similar shape and do not show statistical differences.")
  paste(out, collapse = " ")
}
