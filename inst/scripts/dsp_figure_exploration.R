# Exploration of simulate_dsp_data(scenario = "equal_audpc", equal_final = TRUE)
# settings for the conceptual figure. Research script, not part of the package
# API, and not run during checks. It does not change simulate_dsp_data().
#
# Usage (from R):
#   source(system.file("scripts", "dsp_conceptual_figure.R", package = "r4pde"))
#   source(system.file("scripts", "dsp_figure_exploration.R", package = "r4pde"))
#   ex <- run_dsp_figure_exploration(out_dir = "dsp_figure_candidates")
#
# Steps
#   1. target_control in 0.30-0.50 with the default profiles;
#   2. a grid of single profile shapes (peak or plateau location, left width,
#      plateau length) at each target_control and common final severity; the
#      right width is calibrated by the equal-final constraint;
#   3. triples of shapes with ordered centroids, scored on centroid separation,
#      persistence and maximum-suppression contrasts, among smooth shapes;
#   4. candidate figures and one summary table.
#
# Smoothness diagnostics, per treatment, on the dense truth grid:
#   max_rate        maximum disease progress rate (% per day)
#   rate_ratio      max_rate / maximum progress rate of the untreated control
#   held_flat_days  days on which the treated curve is held flat by the
#                   monotonicity constraint while the control increases
#   dsp_plateau_days days with |dDSP/dt| < 0.01 pp/day while DSP > threshold

dsp_smoothness <- function(sim, threshold = 5) {
  tc <- as.data.frame(sim$truth_curves)
  out <- do.call(rbind, lapply(split(tc, tc$treatment), function(d) {
    d <- d[order(d$time), ]
    dt <- diff(d$time)
    r <- diff(d$severity_true) / dt
    dd <- abs(diff(d$dsp_true) / dt)
    data.frame(treatment = d$treatment[1], max_rate = max(r),
               time_max_rate = d$time[-1][which.max(r)],
               held_flat_days = sum(dt[r < 1e-9 & diff(d$y_control) > 1e-9]),
               dsp_plateau_days = sum(dt[dd < 0.01 & d$dsp_true[-1] > threshold]),
               threshold_crossings = sum(diff(d$dsp_true > threshold) != 0))
  }))
  out$rate_ratio <- out$max_rate / out$max_rate[out$treatment == "Control"]
  out
}

dsp_candidate_table <- function(sim, config, threshold = 5) {
  tm <- as.data.frame(sim$truth_metrics)
  sm <- dsp_smoothness(sim, threshold)
  cal <- as.data.frame(sim$diagnostics$calibration)
  out <- merge(tm, sm, by = "treatment")
  out <- merge(out, cal[, c("treatment", "rel_error", "final_abs_error")],
               by = "treatment", all.x = TRUE)
  pr <- sim$parameters$profiles
  out$profile <- vapply(out$treatment, function(tr) {
    p <- pr[[tr]]
    if (is.null(p)) return(NA_character_)
    sprintf("start=%.1f end=%.1f sd_left=%.1f sd_right=%.2f A=%.2f",
            p$start, p$end, p$sd_left, p$sd_right, p$amplitude)
  }, character(1))
  cbind(config = config, target_control = sim$parameters$target_control,
        final_target = sim$parameters$final_severity, out)
}

# --- Step 2: single-shape grid ------------------------------------------------

dsp_shape_grid <- function() {
  profs <- list()
  for (mu in c(28, 31, 34, 37)) for (sl in c(6, 9, 12, 15))
    profs[[sprintf("E_mu%d_sl%d", mu, sl)]] <- list(start = mu, end = mu, sd_left = sl)
  for (st in c(22, 26, 30, 34)) for (pl in c(0, 8, 16)) for (sl in c(6, 9, 12))
    profs[[sprintf("S_st%d_pl%d_sl%d", st, pl, sl)]] <- list(start = st, end = st + pl, sd_left = sl)
  for (mu in c(44, 47, 50, 53, 56)) for (sl in c(8, 12, 16))
    profs[[sprintf("L_mu%d_sl%d", mu, sl)]] <- list(start = mu, end = mu, sd_left = sl)
  profs
}

# Evaluate one shape at (target_control, final severity) with the package's own
# internal calibration (same grid, constraints and tolerance as the simulator).
dsp_eval_shape <- function(p, c, F, tt, yc, threshold = 5) {
  ns <- asNamespace("r4pde")
  audpc_c <- ns$trapz_vec_internal(tt, yc)
  rc_max <- max(diff(yc) / diff(tt))
  one <- function(sr) {
    p$sd_right <- sr
    g <- ns$.sim_bump(tt, p)
    cal <- ns$.sim_calibrate_amplitude(tt, yc, g, c * audpc_c, TRUE)
    if (!cal$feasible) return(NULL)
    sev <- ns$.sim_realize(yc, cal$A * g, TRUE)
    list(A = cal$A, sev = sev, final = sev[length(sev)], sd_right = sr)
  }
  f <- function(ls) { r <- one(exp(ls)); if (is.null(r)) NA else r$final - F }
  grid <- seq(log(0.2), log(300), length.out = 40)
  v <- vapply(grid, f, numeric(1))
  i <- which(!is.na(v[-1]) & !is.na(v[-length(v)]) & sign(v[-1]) != sign(v[-length(v)]))
  if (!length(i)) return(NULL)
  r <- one(exp(stats::uniroot(f, grid[c(i[1], i[1] + 1)], tol = 1e-12)$root))
  d <- yc - r$sev
  rate <- diff(r$sev) / diff(tt)
  dd <- abs(diff(d) / diff(tt))
  data.frame(sd_right = r$sd_right, A = r$A, max_supp = max(d), t_max = tt[which.max(d)],
             persistence = ns$time_above_internal(tt, d, threshold),
             crossings = sum(diff(d > threshold) != 0),
             centroid = ns$trapz_vec_internal(tt, tt * d) / ns$trapz_vec_internal(tt, d),
             rate_ratio = max(rate) / rc_max,
             held_flat = sum(diff(tt)[rate < 1e-9 & diff(yc) > 1e-9]),
             dsp_plateau = sum(diff(tt)[dd < 0.01 & d[-1] > threshold]))
}

run_dsp_shape_grid <- function(targets = c(0.30, 0.35, 0.40, 0.45, 0.50),
                               finals = seq(55, 73, by = 1.5), threshold = 5) {
  tt <- seq(0, 60, length.out = 2001)              # the simulator's default grid
  yc <- 78 / (1 + exp(-0.13 * (tt - 35)))          # default untreated epidemic
  profs <- dsp_shape_grid()
  rows <- list()
  for (c in targets) for (nm in names(profs)) for (F in finals) {
    r <- dsp_eval_shape(profs[[nm]], c, F, tt, yc, threshold)
    if (is.null(r)) next
    p <- profs[[nm]]
    rows[[length(rows) + 1]] <- cbind(data.frame(c = c, F = F, id = nm, start = p$start,
                                                 end = p$end, sd_left = p$sd_left), r)
  }
  do.call(rbind, rows)
}

# --- Step 3: triples ----------------------------------------------------------

# Among smooth shapes at each (c, F), the triple (ordered by centroid) with the
# largest score: smallest centroid gap + 0.3 x persistence advantage of the
# middle profile (capped at 10 d) + 0.1 x range of maximum suppression + 1 if
# the middle profile has the lowest maximum - 5 x excess of the rate ratio over 1.
dsp_best_triples <- function(grid, max_rate_ratio = 1.2, max_plateau = 3,
                             need_sustained = FALSE) {
  gs <- grid[grid$held_flat < 0.5 & grid$rate_ratio <= max_rate_ratio &
               grid$dsp_plateau < max_plateau, ]
  best <- list()
  for (key in unique(paste(gs$c, gs$F))) {
    x <- gs[paste(gs$c, gs$F) == key, ]
    x <- x[order(x$centroid), ]
    if (nrow(x) < 3) next
    cb <- t(utils::combn(nrow(x), 3))
    a <- x[cb[, 1], ]; b <- x[cb[, 2], ]; d <- x[cb[, 3], ]
    gap <- pmin(b$centroid - a$centroid, d$centroid - b$centroid)
    pgap <- b$persistence - pmax(a$persistence, d$persistence)
    mlow <- b$max_supp < pmin(a$max_supp, d$max_supp)
    mr <- pmax(a$max_supp, b$max_supp, d$max_supp) - pmin(a$max_supp, b$max_supp, d$max_supp)
    rr <- pmax(a$rate_ratio, b$rate_ratio, d$rate_ratio)
    keep <- gap > 0 & (!need_sustained | pgap > 0)
    if (!any(keep)) next
    score <- gap + 0.3 * pmin(pgap, 10) + 0.1 * mr + mlow - 5 * pmax(rr - 1, 0)
    score[!keep] <- -Inf
    i <- which.max(score)
    best[[key]] <- data.frame(
      c = x$c[1], F = x$F[1], P1 = a$id[i], P2 = b$id[i], P3 = d$id[i],
      cen1 = a$centroid[i], cen2 = b$centroid[i], cen3 = d$centroid[i], min_gap = gap[i],
      pers1 = a$persistence[i], pers2 = b$persistence[i], pers3 = d$persistence[i],
      max1 = a$max_supp[i], max2 = b$max_supp[i], max3 = d$max_supp[i],
      rate_ratio = rr[i], score = score[i])
  }
  if (!length(best)) return(NULL)
  out <- do.call(rbind, best)
  out[order(-out$score), ]
}

# Profiles argument for simulate_dsp_data() from a triple (ordered by centroid)
dsp_triple_profiles <- function(triple, grid) {
  ids <- unlist(triple[c("P1", "P2", "P3")])
  nm <- c("Early suppression", "Persistent suppression", "Late suppression")
  stats::setNames(lapply(ids, function(id) {
    r <- grid[grid$id == id & grid$c == triple$c & grid$F == triple$F, ][1, ]
    list(start = r$start, end = r$end, sd_left = r$sd_left, sd_right = r$sd_right)
  }), nm)
}

# --- Step 4: everything -------------------------------------------------------

run_dsp_figure_exploration <- function(out_dir = tempdir(), grid = NULL, n_top = 3,
                                       threshold = 5) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  tabs <- list(); infeasible <- character()
  # 1. target_control with the default profiles
  for (c in c(0.30, 0.35, 0.40, 0.45, 0.50)) {
    sim <- tryCatch(suppressWarnings(r4pde::simulate_dsp_data(
      scenario = "equal_audpc", equal_final = TRUE, noise_sd = 0, return_truth = TRUE,
      seed = 123, target_control = c)), error = function(e) e)
    if (inherits(sim, "error")) {
      infeasible <- c(infeasible, sprintf("target_control = %.2f: %s", c, conditionMessage(sim)))
      next
    }
    cfg <- sprintf("default_tc%.2f", c)
    tabs[[cfg]] <- dsp_candidate_table(sim, cfg, threshold)
    f <- dsp_conceptual_panels(sim, threshold = threshold)
    ggplot2::ggsave(file.path(out_dir, paste0(cfg, ".png")), f$figure, width = 7.2,
                    height = 8, dpi = 300, bg = "white")
  }
  # 2-3. shape search
  if (is.null(grid)) grid <- run_dsp_shape_grid(threshold = threshold)
  saveRDS(grid, file.path(out_dir, "shape_grid.rds"))
  tri <- dsp_best_triples(grid)
  utils::write.csv(tri, file.path(out_dir, "best_triples.csv"), row.names = FALSE)
  # distinct target_control values among the top configurations
  top <- tri[!duplicated(tri$c), ][seq_len(min(n_top, length(unique(tri$c)))), ]
  for (i in seq_len(nrow(top))) {
    pr <- dsp_triple_profiles(top[i, ], grid)
    sim <- r4pde::simulate_dsp_data(scenario = "equal_audpc", equal_final = TRUE,
                                    final_severity = top$F[i], profiles = pr,
                                    noise_sd = 0, return_truth = TRUE, seed = 123,
                                    target_control = top$c[i])
    cfg <- sprintf("shape%d_tc%.2f_F%.1f", i, top$c[i], top$F[i])
    tabs[[cfg]] <- dsp_candidate_table(sim, cfg, threshold)
    f <- dsp_conceptual_panels(sim, threshold = threshold)
    ggplot2::ggsave(file.path(out_dir, paste0(cfg, ".png")), f$figure, width = 7.2,
                    height = 8, dpi = 300, bg = "white")
  }
  tab <- do.call(rbind, tabs); rownames(tab) <- NULL
  utils::write.csv(tab, file.path(out_dir, "candidate_summary.csv"), row.names = FALSE)
  writeLines(if (length(infeasible)) infeasible else "none",
             file.path(out_dir, "infeasible.txt"))
  invisible(list(table = tab, triples = tri, grid = grid, infeasible = infeasible))
}
