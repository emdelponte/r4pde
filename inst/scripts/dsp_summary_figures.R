# Example figures of plot_dsp_summary(), as vector PDF and PNG.
# The trials are simulated; the programme names do not refer to any product.
#
# Usage: Rscript dsp_summary_figures.R [output directory]

library(r4pde)

make_dsp_summary_figures <- function(out_dir = tempdir(), dpi = 300) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  save_figure <- function(p, name) {
    size <- attr(p, "figure_size")
    for (ext in c("pdf", "png")) {
      ggplot2::ggsave(file.path(out_dir, paste0(name, ".", ext)), p, width = size[["width"]],
                      height = size[["height"]], dpi = dpi)
    }
    invisible(p)
  }

  trial <- simulate_dsp_data(
    scenario = "multiple_applications",
    application_times = c(0, 14, 28, 42, 56, 70, 84, 98),
    times = c(seq(0, 98, by = 14), 105, 112, 119),
    profiles = list(
      "Programme A" = list(magnitude = 0.55, duration = 9, decay = 0.08),
      "Programme B" = list(magnitude = 0.50, duration = 9, decay = 0.08),
      "Programme C" = list(magnitude = 0.55, duration = 7, decay = 0.10,
                           application_times = c(0, 14, 28, 42)),
      "Programme D" = list(magnitude = 0.45, duration = 7, decay = 0.10,
                           application_times = c(56, 70))
    ),
    n_rep = 4, noise_sd = 4, block_sd = 2, rho = 0.95, seed = 123
  )
  analyse <- function(data, inference = "tukey", ...) {
    functional_suppression_profiles(
      data, reference = "Control", block = "rep", plot_id = "plot_id", threshold = 5,
      inference = inference, rank_metrics = c("protected_area", "max_suppression", "persistence"),
      response_scale = "percent", show_progress = FALSE, ...)
  }
  fsp <- analyse(trial)
  save_figure(plot(fsp, type = "summary"), "summary_1_default")
  save_figure(plot(fsp, type = "summary", show_centroid = TRUE), "summary_2_centroid")
  save_figure(plot(fsp, type = "summary", order_by = "mean_rank", show_mean_rank = TRUE),
              "summary_3_mean_rank")
  save_figure(plot(fsp, type = "summary", curve_source = "smoothed", show_centroid = TRUE),
              "summary_4_smoothed")
  save_figure(plot(analyse(trial, "none"), type = "summary"), "summary_5_no_inference")

  # Same AUDPC and final severity, smooth profiles of dsp_conceptual_figure.R
  equal <- simulate_dsp_data(
    scenario = "equal_audpc", target_control = 0.30, equal_final = TRUE, final_severity = 62.5,
    profiles = list(
      "Early-weighted" = list(start = 34, end = 34, sd_left = 12, sd_right = 44.7),
      "Intermediate" = list(start = 50, end = 50, sd_left = 16, sd_right = 10.1),
      "Late-weighted" = list(start = 47, end = 47, sd_left = 8, sd_right = 10)
    ),
    noise_sd = 1, n_rep = 4, seed = 123
  )
  save_figure(plot(analyse(equal, k = 3), type = "summary", show_centroid = TRUE,
                   show_final_severity = TRUE), "summary_6_equal_audpc")
  # Without caption, for a manuscript with its own figure legend
  save_figure(plot(fsp, type = "summary", caption = NULL), "summary_7_no_caption")
  p <- plot(fsp, type = "summary", show_centroid = TRUE, caption = NULL)
  save_figure(p, "summary_8_centroid_no_caption")
  writeLines(attr(p, "caption"), file.path(out_dir, "summary_caption.txt"))
  utils::write.csv(fsp$summary_table, file.path(out_dir, "summary_table.csv"), row.names = FALSE)
  invisible(fsp)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  make_dsp_summary_figures(if (length(args) > 0) args[1] else tempdir())
}
