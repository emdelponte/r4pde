# Conceptual figure: treatments with equal AUDPC and different temporal
# suppression profiles. Research script, not part of the package API.
#
# Usage (from R):
#   source(system.file("scripts", "dsp_conceptual_figure.R", package = "r4pde"))
#   make_dsp_conceptual_figure(out_dir = "figures")
#
# Needs ggplot2 and patchwork. Everything drawn is computed from
# simulate_dsp_data(); no value or annotation is hard-coded.

make_dsp_conceptual_figure <- function(out_dir = tempdir(), focal = "Persistent suppression",
                                       threshold = 5, target_control = 0.5,
                                       equal_final = FALSE, width_in = 7.2,
                                       height_in = 8, dpi = 600) {
  stopifnot(requireNamespace("ggplot2", quietly = TRUE),
            requireNamespace("patchwork", quietly = TRUE))
  library(ggplot2)
  sim <- r4pde::simulate_dsp_data(scenario = "equal_audpc", threshold = threshold,
                                  target_control = target_control,
                                  equal_final = equal_final, noise_sd = 0,
                                  return_truth = TRUE)
  tc <- sim$truth_curves
  tm <- sim$truth_metrics
  trts <- unique(tc$treatment)
  # Okabe-Ito colours, one per treatment across all panels
  pal <- stats::setNames(c("#595959", "#D55E00", "#009E73", "#0072B2")[seq_along(trts)], trts)
  ltys <- stats::setNames(c("dashed", "solid", "solid", "solid")[seq_along(trts)], trts)
  tc$treatment <- factor(tc$treatment, levels = trts)
  t_end <- max(tc$time)
  span <- diff(range(tc$time))

  base <- theme_classic(base_size = 9) +
    theme(axis.text = element_text(size = 7, colour = "black"),
          axis.title = element_text(size = 8),
          legend.position = "none",
          plot.title = element_text(size = 8, hjust = 0),
          plot.tag = element_text(size = 10, face = "bold"),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))

  end_labels <- function(d, y) {
    e <- d[d$time == t_end, ]
    e$y <- e[[y]]
    # spread labels that would overlap (minimum gap 7% of the y range)
    o <- order(e$y); gap <- 0.07 * diff(range(d[[y]]))
    yy <- e$y[o]
    e$y_lab <- NA_real_
    for (i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + gap)
    e$y_lab[o] <- yy
    e$label <- sub(" suppression", "", as.character(e$treatment))
    e
  }

  # A: disease progress curves
  la <- end_labels(tc, "severity_true")
  pA <- ggplot(tc, aes(time, severity_true, colour = treatment, linetype = treatment)) +
    geom_line(linewidth = 0.8) +
    geom_text(data = la, aes(x = t_end + 0.02 * span, y = y_lab, label = label),
              hjust = 0, size = 7 / .pt) +
    scale_colour_manual(values = pal) + scale_linetype_manual(values = ltys) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.28))) +
    coord_cartesian(clip = "off") +
    labs(x = "Time (days)", y = "Disease severity (%)",
         title = "Equal AUDPC, different disease progress") + base

  # B: suppression profiles
  trt_only <- tc[tc$treatment != trts[1], ]
  lb <- end_labels(trt_only, "dsp_true")
  pB <- ggplot(trt_only, aes(time, dsp_true, colour = treatment)) +
    geom_line(linewidth = 0.8) +
    geom_text(data = lb, aes(x = t_end + 0.02 * span, y = y_lab, label = label),
              hjust = 0, size = 7 / .pt) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.28))) +
    coord_cartesian(clip = "off") +
    labs(x = "Time (days)", y = "Disease suppression (pp)",
         title = "Disease suppression profiles") + base

  # C: geometry of the four descriptors for one profile
  d <- tc[tc$treatment == focal, ]
  m <- tm[tm$treatment == focal, ]
  above <- d$dsp_true > threshold
  r <- rle(above); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  iv <- data.frame(x0 = d$time[starts[r$values]], x1 = d$time[ends[r$values]])
  ymax <- max(d$dsp_true)
  pC <- ggplot(d, aes(time, dsp_true)) +
    geom_area(fill = pal[[focal]], alpha = 0.18) +
    geom_line(colour = pal[[focal]], linewidth = 0.8) +
    geom_hline(yintercept = threshold, linetype = "dotted", colour = "grey30") +
    geom_segment(data = iv, aes(x = x0, xend = x1, y = threshold, yend = threshold),
                 inherit.aes = FALSE, colour = "black", linewidth = 1.6) +
    geom_vline(xintercept = m$centroid, linetype = "dashed", colour = "grey30") +
    geom_point(data = data.frame(time = m$time_max_suppression, dsp_true = m$max_suppression),
               size = 2, colour = "black") +
    annotate("text", x = m$time_max_suppression, y = m$max_suppression + 0.08 * ymax,
             label = sprintf("Maximum %.1f pp", m$max_suppression), size = 7 / .pt) +
    annotate("text", x = m$centroid + 0.01 * span, y = 0.45 * ymax, hjust = 0,
             label = sprintf("Centroid\nday %.1f", m$centroid), size = 7 / .pt) +
    annotate("text", x = m$centroid - 0.02 * span, y = 0.6 * ymax, hjust = 1,
             label = sprintf("Protected area\n%.0f pp·days", m$protected_area),
             size = 7 / .pt) +
    annotate("text", x = min(iv$x0), y = threshold - 0.06 * ymax, hjust = 0,
             label = sprintf("Persistence %.1f days above %g pp", m$persistence, threshold),
             size = 7 / .pt) +
    scale_y_continuous(expand = expansion(mult = c(0.12, 0.15))) +
    labs(x = "Time (days)", y = "Disease suppression (pp)",
         title = paste("Descriptors of the", tolower(sub(" suppression", "", focal)), "profile")) +
    base

  # D: conventional versus functional descriptors
  desc <- rbind(
    data.frame(treatment = tm$treatment, descriptor = "AUDPC (%·days)", value = tm$audpc),
    data.frame(treatment = tm$treatment, descriptor = "Final severity (%)", value = tm$final_severity),
    data.frame(treatment = tm$treatment, descriptor = "Maximum suppression (pp)", value = tm$max_suppression),
    data.frame(treatment = tm$treatment, descriptor = "Persistence (days)", value = tm$persistence),
    data.frame(treatment = tm$treatment, descriptor = "Centroid (day)", value = tm$centroid)
  )
  desc <- desc[desc$treatment != trts[1], ]
  desc$descriptor <- factor(desc$descriptor, levels = unique(desc$descriptor))
  desc$treatment <- factor(sub(" suppression", "", desc$treatment),
                           levels = rev(sub(" suppression", "", trts[-1])))
  palD <- stats::setNames(pal[-1], sub(" suppression", "", names(pal)[-1]))
  pD <- ggplot(desc, aes(value, treatment, colour = treatment)) +
    geom_segment(aes(x = 0, xend = value, yend = treatment), colour = "grey75", linewidth = 0.4) +
    geom_point(size = 2) +
    facet_wrap(~descriptor, nrow = 1, scales = "free_x",
               labeller = label_wrap_gen(width = 12)) +
    scale_colour_manual(values = palD) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12)), limits = c(0, NA),
                       n.breaks = 3) +
    labs(x = NULL, y = NULL, title = "Conventional and functional descriptors") +
    base + theme(strip.background = element_blank(),
                 strip.text = element_text(size = 7, hjust = 0),
                 panel.spacing.x = grid::unit(6, "pt"),
                 panel.grid.major.y = element_blank(),
                 panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))

  fig <- (pA + pB) / pC / pD + patchwork::plot_layout(heights = c(1, 1, 0.55)) +
    patchwork::plot_annotation(tag_levels = "A")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  f_pdf <- file.path(out_dir, "dsp_conceptual_figure.pdf")
  f_png <- file.path(out_dir, "dsp_conceptual_figure.png")
  ggsave(f_pdf, fig, width = width_in, height = height_in, device = grDevices::pdf)
  ggsave(f_png, fig, width = width_in, height = height_in, dpi = dpi, bg = "white")
  invisible(list(figure = fig, files = c(f_pdf, f_png), sim = sim))
}
