# Conceptual figure: treatments with equal AUDPC (and, by default, equal final
# severity) but different temporal suppression profiles. Research script, not
# part of the package API.
#
# Usage (from R):
#   source(system.file("scripts", "dsp_conceptual_figure.R", package = "r4pde"))
#   make_dsp_conceptual_figure(out_dir = "figures")
#
# Needs ggplot2 and patchwork. Everything drawn is computed from
# simulate_dsp_data(); no value or annotation is hard-coded. Arguments not
# listed below are passed to simulate_dsp_data() (for example `profiles`).

make_dsp_conceptual_figure <- function(out_dir = tempdir(),
                                       target_control = 0.30,
                                       equal_final = TRUE,
                                       final_severity = 62.5,
                                       profiles = dsp_figure_profiles(),
                                       threshold = 5,
                                       focal = NULL,
                                       file_stem = "dsp_conceptual_figure",
                                       width_in = 7.2, height_in = 8,
                                       dpi = 600, ...) {
  stopifnot(requireNamespace("ggplot2", quietly = TRUE),
            requireNamespace("patchwork", quietly = TRUE))
  sim <- r4pde::simulate_dsp_data(scenario = "equal_audpc", threshold = threshold,
                                  target_control = target_control,
                                  equal_final = equal_final,
                                  final_severity = if (isTRUE(equal_final)) final_severity,
                                  profiles = profiles,
                                  noise_sd = 0, return_truth = TRUE, seed = 123, ...)
  fig <- dsp_conceptual_panels(sim, threshold = threshold, focal = focal)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  f_pdf <- file.path(out_dir, paste0(file_stem, ".pdf"))
  f_png <- file.path(out_dir, paste0(file_stem, ".png"))
  ggplot2::ggsave(f_pdf, fig$figure, width = width_in, height = height_in,
                  device = grDevices::pdf)
  ggplot2::ggsave(f_png, fig$figure, width = width_in, height = height_in, dpi = dpi,
                  bg = "white")
  invisible(c(fig, list(files = c(f_pdf, f_png), sim = sim)))
}

# Profile shapes used for the figure: the best smooth configuration of
# inst/scripts/dsp_figure_exploration.R (target_control = 0.30, common final
# severity 62.5%). Under equal_final = TRUE the right-hand widths are
# recalibrated, so `sd_right` is only a starting value. The names are those of
# the simulator's defaults; the figure relabels the profiles from their
# realized centroids, persistence and maxima.
dsp_figure_profiles <- function() {
  list(
    "Early suppression" = list(start = 34, end = 34, sd_left = 12, sd_right = 44.7),
    "Persistent suppression" = list(start = 50, end = 50, sd_left = 16, sd_right = 10.1),
    "Late suppression" = list(start = 47, end = 47, sd_left = 8, sd_right = 10)
  )
}

# Build the four panels from a simulate_dsp_data(return_truth = TRUE) result.
dsp_conceptual_panels <- function(sim, threshold = 5, focal = NULL) {
  library(ggplot2)
  tc <- as.data.frame(sim$truth_curves)
  tm <- as.data.frame(sim$truth_metrics)
  trts <- unique(tc$treatment)
  ctrl <- trts[1]
  treated <- trts[-1]

  # Labels follow the realized profiles (three treatments): ordered by centroid,
  # the first is "Early-weighted" and the last "Late-weighted"; the middle one is
  # "Sustained" only if it also has the longest persistence and the lowest
  # maximum, and "Intermediate" otherwise.
  lab <- stats::setNames(trts, trts)
  if (length(treated) == 3) {
    tt3 <- tm[match(treated, tm$treatment), ]
    o <- order(tt3$centroid)
    mid <- o[2]
    sustained <- tt3$persistence[mid] > max(tt3$persistence[-mid]) &&
      tt3$max_suppression[mid] < min(tt3$max_suppression[-mid])
    lab[treated[o]] <- c("Early-weighted", if (sustained) "Sustained" else "Intermediate",
                         "Late-weighted")
    # keep the treatments in centroid order in legends and panel D
    trts <- c(ctrl, treated[o]); treated <- treated[o]
  }
  lab[ctrl] <- "Untreated"
  lab <- lab[trts]
  tc$label <- factor(lab[tc$treatment], levels = lab)
  tm$label <- factor(lab[tm$treatment], levels = lab)

  # Okabe-Ito colours, one per treatment across all panels
  pal <- stats::setNames(c("#595959", "#D55E00", "#009E73", "#0072B2")[seq_along(trts)], lab)
  ltys <- stats::setNames(c("dashed", rep("solid", length(treated))), lab)
  t0 <- min(tc$time); t_end <- max(tc$time); span <- t_end - t0

  base <- theme_classic(base_size = 9) +
    theme(axis.text = element_text(size = 7, colour = "black"),
          axis.title = element_text(size = 8),
          legend.position = "none",
          plot.title = element_text(size = 8, hjust = 0),
          plot.tag = element_text(size = 10, face = "bold"),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))

  # Direct labels at the right end; labels that would overlap are spread
  # vertically and joined to their curve end by a leader line.
  end_labels <- function(d, y, yrange) {
    e <- d[d$time == t_end, ]
    e$y <- e[[y]]
    gap <- 0.075 * yrange
    o <- order(e$y)
    yy <- e$y[o]
    for (i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + gap)
    # centre the spread block on the mean of the ends it contains
    shift <- mean(yy) - mean(e$y[o])
    if (diff(range(e$y)) < gap * (length(yy) - 1)) yy <- yy - shift
    e$y_lab <- NA_real_
    e$y_lab[o] <- yy
    e$x_lab <- t_end + 0.08 * span
    e$leader <- abs(e$y_lab - e$y) > 0.01 * yrange
    e
  }
  label_layer <- function(e) {
    list(
      geom_segment(data = e[e$leader, , drop = FALSE],
                   aes(x = t_end + 0.005 * span, xend = x_lab - 0.01 * span,
                       y = y, yend = y_lab, colour = label),
                   linewidth = 0.3, inherit.aes = FALSE),
      geom_text(data = e, aes(x = x_lab, y = y_lab, label = label, colour = label),
                hjust = 0, size = 7 / .pt, inherit.aes = FALSE)
    )
  }

  # A: disease progress curves
  la <- end_labels(tc, "severity_true", diff(range(tc$severity_true)))
  pA <- ggplot(tc, aes(time, severity_true, colour = label, linetype = label)) +
    geom_line(linewidth = 0.8) +
    label_layer(la) +
    scale_colour_manual(values = pal) + scale_linetype_manual(values = ltys) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.36))) +
    coord_cartesian(clip = "off") +
    labs(x = "Time (days)", y = "Disease severity (%)",
         title = if (isTRUE(sim$parameters$equal_final)) "Equal AUDPC and final severity" else "Equal AUDPC") +
    base

  # B: suppression profiles
  trt_only <- tc[tc$treatment != ctrl, ]
  lb <- end_labels(trt_only, "dsp_true", diff(range(trt_only$dsp_true)))
  pB <- ggplot(trt_only, aes(time, dsp_true, colour = label)) +
    geom_hline(yintercept = threshold, linetype = "dotted", colour = "grey55") +
    geom_line(linewidth = 0.8) +
    label_layer(lb) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.36))) +
    coord_cartesian(clip = "off") +
    labs(x = "Time (days)", y = "Disease suppression (pp)",
         title = "Disease suppression profiles") + base

  # C: descriptors of one profile. Default: a profile with a unique maximum,
  # two threshold crossings and the largest gap between centroid and time of
  # maximum (asymmetry).
  if (is.null(focal)) focal <- dsp_pick_focal(tc, tm, treated, threshold)
  d <- tc[tc$treatment == focal, ]
  m <- tm[tm$treatment == focal, ]
  above <- d$dsp_true > threshold
  r <- rle(above); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  iv <- data.frame(x0 = d$time[starts[r$values]], x1 = d$time[ends[r$values]])
  open_end <- utils::tail(above, 1)
  ymax <- max(d$dsp_true)
  left_of_max <- m$centroid < m$time_max_suppression
  pers_txt <- sprintf("Persistence %.1f days\nabove %g pp%s", m$persistence, threshold,
                      if (open_end) "\n(limited by the\nobservation period)" else "")
  pC <- ggplot(d, aes(time, dsp_true)) +
    geom_area(fill = pal[[as.character(m$label)]], alpha = 0.18) +
    geom_line(colour = pal[[as.character(m$label)]], linewidth = 0.8) +
    geom_hline(yintercept = threshold, linetype = "dotted", colour = "grey30") +
    geom_segment(data = iv, aes(x = x0, xend = x1, y = threshold, yend = threshold),
                 inherit.aes = FALSE, colour = "black", linewidth = 1.6) +
    # centroid line stops below the label of the maximum
    annotate("segment", x = m$centroid, xend = m$centroid, y = 0, yend = 0.98 * ymax,
             linetype = "dashed", colour = "grey30") +
    annotate("segment", x = m$time_max_suppression, xend = m$time_max_suppression,
             y = 0, yend = m$max_suppression, colour = "grey30", linewidth = 0.3) +
    geom_point(data = data.frame(time = m$time_max_suppression, dsp_true = m$max_suppression),
               size = 2, colour = "black") +
    annotate("text", x = m$time_max_suppression, y = m$max_suppression + 0.09 * ymax,
             label = sprintf("Maximum %.1f pp at day %.1f", m$max_suppression,
                             m$time_max_suppression), size = 7 / .pt) +
    # centroid label on the side of the maximum, protected area on the other
    annotate("text", x = m$centroid + if (left_of_max) 0.01 * span else -0.01 * span,
             y = 0.72 * ymax, hjust = if (left_of_max) 0 else 1,
             label = sprintf("Centroid\nday %.1f", m$centroid), size = 7 / .pt) +
    annotate("text", x = m$centroid + if (left_of_max) -0.015 * span else 0.015 * span,
             y = 0.42 * ymax, hjust = if (left_of_max) 1 else 0,
             label = sprintf("Protected area\n%.0f pp·days", m$protected_area),
             size = 7 / .pt) +
    # left of the first crossing, above the threshold, where the profile is
    # still below it, so the text crosses no line
    annotate("text", x = min(iv$x0) - 0.01 * span, y = threshold + 0.05 * ymax,
             hjust = 1, vjust = 0, label = pers_txt, size = 7 / .pt, lineheight = 0.95) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16)),
                       breaks = function(l) { b <- pretty(c(0, l[2])); b[b >= 0] }) +
    labs(x = "Time (days)", y = "Disease suppression (pp)",
         title = paste0("Functional descriptors of disease suppression (",
                        tolower(as.character(m$label)), " profile)")) +
    base

  # D: conventional versus functional descriptors
  tmt <- tm[tm$treatment != ctrl, ]
  desc <- rbind(
    data.frame(label = tmt$label, descriptor = "AUDPC\n(%·days)", value = tmt$audpc),
    data.frame(label = tmt$label, descriptor = "Final severity\n(%)", value = tmt$final_severity),
    data.frame(label = tmt$label, descriptor = "Maximum\nsuppression (pp)", value = tmt$max_suppression),
    data.frame(label = tmt$label, descriptor = "Persistence\n(days)", value = tmt$persistence),
    data.frame(label = tmt$label, descriptor = "Centroid\n(day)", value = tmt$centroid)
  )
  desc$descriptor <- factor(desc$descriptor, levels = unique(desc$descriptor))
  desc$label <- factor(as.character(desc$label), levels = rev(levels(tm$label)[-1]))
  # a common reference line where the values coincide (equal AUDPC, final severity)
  ref <- do.call(rbind, lapply(split(desc, desc$descriptor), function(x) {
    if (diff(range(x$value)) <= 1e-6 * max(abs(x$value))) {
      data.frame(descriptor = x$descriptor[1], value = x$value[1])
    }
  }))
  pD <- ggplot(desc, aes(value, label, colour = label)) +
    geom_segment(aes(x = 0, xend = value, yend = label), colour = "grey75", linewidth = 0.4) +
    { if (!is.null(ref) && nrow(ref)) geom_vline(data = ref, aes(xintercept = value),
                                                 linetype = "dotted", colour = "grey35") } +
    geom_point(size = 2) +
    facet_wrap(~descriptor, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = pal) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15)), limits = c(0, NA),
                       breaks = function(l) { b <- pretty(c(0, l[2]), n = 3); b[b <= l[2]] }) +
    labs(x = NULL, y = NULL, title = "Conventional and functional descriptors") +
    base + theme(strip.background = element_blank(),
                 strip.text = element_text(size = 7, hjust = 0, lineheight = 0.95),
                 panel.spacing.x = grid::unit(14, "pt"),
                 plot.margin = margin(5.5, 12, 5.5, 5.5),
                 panel.grid.major.y = element_blank(),
                 panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))

  top <- patchwork::wrap_plots(pA, pB, nrow = 1)
  fig <- patchwork::wrap_plots(top, pC, pD, ncol = 1, heights = c(1, 1, 0.55)) +
    patchwork::plot_annotation(tag_levels = "A")
  list(figure = fig, panels = list(A = pA, B = pB, C = pC, D = pD), focal = focal,
       labels = lab)
}

dsp_pick_focal <- function(tc, tm, treated, threshold) {
  score <- sapply(treated, function(tr) {
    d <- tc[tc$treatment == tr, ]
    m <- tm[tm$treatment == tr, ]
    n_max <- sum(abs(d$dsp_true - max(d$dsp_true)) < 1e-6 * max(d$dsp_true))
    # a unique maximum: the top is a point, not a plateau (under 2% of the grid)
    unique_max <- n_max <= 0.02 * nrow(d)
    crossings <- sum(diff(d$dsp_true > threshold) != 0)
    asym <- abs(m$centroid - m$time_max_suppression)
    unique_max * (100 * (crossings == 2) + asym)
  })
  treated[which.max(score)]
}
