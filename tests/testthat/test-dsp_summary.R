# Graphical and numerical summaries of functional suppression profiles

trapz <- function(t, y) sum(diff(t) * (utils::head(y, -1) + utils::tail(y, -1)) / 2)

# RCBD with known plot curves; treatments scale the control epidemic
make_trial <- function(eff = c(Untreated = 0, A = 0.6, B = 0.55, C = 0.2),
                       blocks = 4, times = c(0, 7, 15, 28, 40, 60), sd = 1.5, seed = 1) {
  set.seed(seed)
  d <- expand.grid(time = times, block = paste0("b", seq_len(blocks)),
                   trt = names(eff), stringsAsFactors = FALSE)
  d$plot <- paste(d$trt, d$block, sep = "-")
  ctrl <- 70 / (1 + exp(-0.15 * (d$time - 30)))
  plot_eff <- stats::rnorm(length(unique(d$plot)), 0, sd)
  d$sev <- pmax(0, ctrl * (1 - eff[d$trt]) + plot_eff[match(d$plot, unique(d$plot))] * d$time / 60)
  d
}

fit <- function(d, ..., reference = "Untreated", k = 2) {
  suppressMessages(suppressWarnings(functional_suppression_profiles(
    d, reference = reference, time = "time", response = "sev", treatment = "trt",
    k = k, show_progress = FALSE, family_try = "quasibinomial", ...)))
}

has_inference <- function() {
  skip_if_not_installed("emmeans")
  skip_if_not_installed("multcompView")
}

trial <- make_trial()
fsp0 <- fit(trial, block = "block", plot_id = "plot")
cells <- function(p, column, part = "value") {
  z <- attr(p, "dsp_layout")$cells
  z <- z[z$column == column & z$part == part, ]
  stats::setNames(z$label, z$row)
}

test_that("AUDPC and efficacy are computed from plots with the actual times", {
  ref <- sapply(split(trial, trial$plot), function(z) trapz(z$time, z$sev))
  pd <- fsp0$conventional$plot_data
  expect_equal(pd$audpc[match(names(ref), sub("^all \\| ", "", pd$unit))], unname(ref))
  m <- tapply(ref, sub("-.*", "", names(ref)), mean)
  tab <- fsp0$summary_table
  expect_equal(tab$audpc, as.numeric(m[tab$treatment]))
  expect_equal(tab$efficacy[1:3], as.numeric(100 * (1 - m[tab$treatment[1:3]] / m["Untreated"])))
  expect_true(is.na(tab$efficacy[4]))
  expect_equal(tab$n_rep, rep(4L, 4))
  end <- with(trial[trial$time == 60, ], tapply(sev, trt, mean))
  expect_equal(tab$final_severity, as.numeric(end[tab$treatment]))
  expect_true(all(vapply(tab[c("audpc", "efficacy", "persistence", "mean_rank")], is.numeric, NA)))
})

test_that("descriptors are those of functional_summary() for the chosen source", {
  tab <- fsp0$summary_table[1:3, ]
  obs <- fsp0$summary[match(tab$treatment, fsp0$summary$trt), ]
  for (v in c("protected_area", "max_suppression", "persistence", "centroid", "time_max_suppression")) {
    expect_equal(tab[[v]], obs[[v]])
  }
  cv <- fsp0$dsp_curves$curves
  cv$mu <- cv$mu * 100
  s <- functional_summary(cv, response = "mu", treatment = "trt", threshold = 5)
  sm <- summary_dsp_table(fsp0, curve_source = "smoothed")[1:3, ]
  s <- s[match(sm$treatment, s$trt), ]
  expect_equal(sm$max_suppression, s$max_suppression)
  expect_equal(sm$persistence, s$persistence)
  expect_equal(unique(sm$curve_source), "smoothed")
  expect_equal(sm$mean_rank, rank_dsp(s)$average_rank)
  p <- plot_dsp_summary(fsp0, curve_source = "smoothed")
  spark <- attr(p, "dsp_layout")$sparklines
  expect_equal(max(spark$dsp), max(sm$max_suppression))
  expect_match(p$labels$caption, "smoothed")
  expect_match(plot_dsp_summary(fsp0)$labels$caption, "observed")
})

test_that("every ordering keeps the reference last", {
  for (o in r4pde:::.dsp_order_choices) {
    tab <- summary_dsp_table(fsp0, order_by = o)
    expect_equal(tab$treatment[4], "Untreated")
    v <- switch(o, original = match(tab$treatment, unique(trial$trt)), profile = as.integer(tab$profile),
                tab[[o]])[1:3]
    up <- o %in% c("original", "profile", "audpc", "final_severity", "mean_rank", "centroid")
    expect_false(is.unsorted(if (up) v else -v), info = o)
  }
  expect_equal(unname(cells(plot(fsp0, type = "summary"), "treatment")), fsp0$summary_table$treatment)
})

test_that("RCBD comparisons and letters match an independent model", {
  has_inference()
  f <- fit(trial, block = "block", plot_id = "plot", inference = "tukey")
  d <- stats::aggregate(sev ~ trt + block, trial, length)
  d$audpc <- mapply(function(a, b) with(trial[trial$trt == a & trial$block == b, ], trapz(time, sev)),
                    d$trt, d$block)
  d$trt <- factor(d$trt, levels = unique(trial$trt))
  tk <- stats::TukeyHSD(stats::aov(audpc ~ block + trt, d), "trt")$trt
  pw <- f$inference$outcomes$audpc$pairwise
  i <- match(paste(pw$treatment_2, pw$treatment_1, sep = "-"), rownames(tk))
  expect_equal(pw$p_adjusted, unname(tk[i, "p adj"]), tolerance = 1e-4)
  expect_equal(-pw$estimate, unname(tk[i, "diff"]))
  expect_s3_class(f$inference$outcomes$audpc$model, "lm")
  expect_equal(f$inference$outcomes$audpc$df_residual, 9)

  tab <- f$summary_table
  L <- stats::setNames(strsplit(tab$statistical_letters, ""), tab$treatment)
  share <- mapply(function(a, b) length(intersect(L[[a]], L[[b]])) > 0, pw$treatment_1, pw$treatment_2)
  expect_equal(unname(share), pw$p_adjusted >= 0.05)
  expect_true("a" %in% L[[which.min(tab$audpc[match(names(L), tab$treatment)])]])
  expect_equal(unname(cells(plot(f, type = "summary"), "audpc", "suffix")), tab$statistical_letters)

  fs <- summary_dsp_table(f, efficacy_basis = "final_severity")
  expect_equal(fs$statistical_letters,
               with(f$inference$outcomes$final_severity$estimates, letters[match(fs$treatment, treatment)]))
  p <- plot_dsp_summary(f, efficacy_basis = "final_severity")
  expect_match(p$labels$caption, "difference in final\\s+severity")
  expect_length(cells(p, "audpc"), 0)
})

test_that("unbalanced trials use estimated means and report excluded plots", {
  has_inference()
  d <- trial[!(trial$plot == "A-b1"), ]                   # missing plot
  d <- d[!(d$plot == "B-b2" & d$time == 15), ]            # gap inside the window
  d$sev[d$plot == "C-b3" & d$time == 60] <- NA            # no final assessment
  expect_warning(
    f <- suppressMessages(functional_suppression_profiles(
      d, reference = "Untreated", time = "time", response = "sev", treatment = "trt", k = 2,
      block = "block", plot_id = "plot", inference = "tukey", show_progress = FALSE,
      response_scale = "percent", family_try = "quasibinomial")),
    "not assessed over the whole observation window")
  pd <- f$conventional$plot_data
  expect_true(is.na(pd$audpc[grepl("C-b3", pd$unit)]))
  b2 <- d[d$plot == "B-b2", ]
  expect_equal(pd$audpc[grepl("B-b2", pd$unit)], trapz(b2$time, b2$sev))
  ok <- pd[!is.na(pd$audpc), ]
  ref <- stats::lm(audpc ~ treatment + block, ok)
  grid <- expand.grid(treatment = unique(ok$treatment), block = unique(ok$block))
  m <- tapply(stats::predict(ref, grid), grid$treatment, mean)
  tab <- f$summary_table
  expect_equal(tab$audpc, as.numeric(m[tab$treatment]))
  expect_equal(tab$audpc_observed, as.numeric(tapply(ok$audpc, ok$treatment, mean)[tab$treatment]))
  expect_equal(tab$efficacy[1:3], as.numeric(100 * (1 - m[tab$treatment[1:3]] / m["Untreated"])))
  expect_equal(tab$n_rep[tab$treatment == "A"], 3L)
})

test_that("completely randomized designs must be requested", {
  has_inference()
  expect_error(fit(trial, plot_id = "plot", inference = "tukey"), "needs the experimental design")
  expect_error(fit(trial, inference = "tukey", design = "crd"), "needs `plot_id`")
  f <- fit(trial, plot_id = "plot", inference = "tukey", design = "crd")
  expect_equal(f$inference$outcomes$audpc$df_residual, 12)
  expect_error(fit(trial, block = "block", design = "crd"), "ignores blocks")
})

test_that("invalid units and insufficient replication give no letters", {
  has_inference()
  expect_error(fit(trial, plot_id = "block"), "one value of 'trt'")
  expect_error(fit(trial, block = "nope"), "must name one column")
  one <- trial[!(trial$trt == "A" & trial$block != "b1"), ]
  expect_warning(
    f <- suppressMessages(functional_suppression_profiles(
      one, reference = "Untreated", time = "time", response = "sev", treatment = "trt", k = 2,
      block = "block", inference = "tukey", show_progress = FALSE, response_scale = "percent", family_try = "quasibinomial")),
    "fewer than two experimental units")
  expect_true(all(is.na(f$summary_table$statistical_letters)))
  expect_message(p <- plot_dsp_summary(f, show_letters = TRUE), "No statistical letters")
  expect_length(cells(p, "audpc", "suffix"), 0)
  # treatments confined to different blocks cannot be compared
  split_blocks <- trial[ifelse(trial$trt %in% c("Untreated", "A"), trial$block %in% c("b1", "b2"),
                               trial$block %in% c("b3", "b4")), ]
  f <- fit(split_blocks, block = "block", inference = "tukey")
  expect_match(f$inference$outcomes$audpc$reason, "not estimable")
  expect_false(f$inference$outcomes$audpc$available)
})

test_that("letters appear only with inference and can be hidden", {
  expect_true(all(is.na(fsp0$summary_table$statistical_letters)))
  p <- plot(fsp0, type = "summary")
  expect_length(cells(p, "audpc", "suffix"), 0)
  expect_no_match(p$labels$caption, "letter")
  has_inference()
  f <- fit(trial, block = "block", inference = "tukey")
  expect_length(cells(plot_dsp_summary(f, show_letters = FALSE), "audpc", "suffix"), 0)
})

test_that("external comparisons are validated and used", {
  ext <- data.frame(trt = c("A", "B", "C", "Untreated"),
                    emmean = fsp0$summary_table$audpc[match(c("A", "B", "C", "Untreated"),
                                                            fsp0$summary_table$treatment)] + 1,
                    .group = c(" a ", " a ", "  b", "  b"))
  f <- fit(trial, block = "block", comparisons = ext)
  tab <- f$summary_table
  expect_equal(tab$statistical_letters[match(ext$trt, tab$treatment)], c("a", "a", "b", "b"))
  expect_equal(tab$audpc[match(ext$trt, tab$treatment)], ext$emmean)
  expect_match(plot_dsp_summary(f)$labels$caption, "external")
  expect_error(fit(trial, comparisons = ext[-4, ]), "do not match")
  expect_error(fit(trial, comparisons = transform(ext, trt = c("A", "B", "X", "Untreated"))), "Not in the data: X")
  expect_error(fit(trial, comparisons = transform(ext, outcome = "yield")), "audpc")
  expect_warning(suppressMessages(functional_suppression_profiles(
    trial, reference = "Untreated", response = "sev", treatment = "trt", k = 2, show_progress = FALSE,
    response_scale = "percent", family_try = "quasibinomial", comparisons = transform(ext, emmean = log(emmean)))), "differ from the observed means")
})

test_that("negative suppression and negative efficacy are kept", {
  d <- make_trial(c(Untreated = 0, A = 0.5, B = 0.3, Worse = -0.15))
  f <- fit(d, block = "block")
  tab <- f$summary_table
  expect_lt(tab$efficacy[tab$treatment == "Worse"], 0)
  p <- plot(f, type = "summary")
  lay <- attr(p, "dsp_layout")
  expect_equal(min(lay$sparklines$dsp), min(f$contrast$DSP))
  expect_lt(lay$limits[1], 0)
  expect_match(cells(p, "efficacy")[["3"]], "^-")
  a <- r4pde:::.dsp_area(c(0, 10, 20), c(10, -10, -10), 1, NA)
  expect_setequal(a$sign, c("positive", "negative"))
  expect_true(5 %in% a$time)
  expect_match(gsub("\\s+", " ", plot_dsp_summary(f, curve_source = "smoothed")$labels$caption), "bounded at zero")
})

test_that("a zero reference AUDPC gives NA efficacy with a warning", {
  expect_warning(e <- r4pde:::.dsp_efficacy(c(1, 0), c(0, 0), "AUDPC"), "not defined")
  expect_true(all(is.na(e)))
  expect_equal(r4pde:::.dsp_efficacy(12, 10), -20)
  d <- trial
  d$sev[d$trt == "Untreated"] <- 0
  d$sev[d$trt == "A" & d$time > 20] <- 0
  w <- testthat::capture_warnings(r4pde:::.dsp_conventional(
    d, "Untreated", "time", "sev", "trt", NULL, unique(d$trt), "block", NULL, "none", "rcbd", 0.05, NULL))
  expect_match(w, "reference AUDPC is zero")
})

test_that("the threshold sets the persistence and its heading", {
  f <- fit(trial, block = "block", threshold = 12)
  p <- plot(f, type = "summary")
  expect_true("days above 12 pp" %in% cells(p, "persistence", "heading"))
  by_hand <- with(f$contrast[f$contrast$trt == "A", ], {
    up <- DSP > 12
    sum(diff(time)[up[-1] & up[-length(up)]])
  })
  expect_equal(f$summary_table$persistence[f$summary_table$treatment == "A"], by_hand)
  lim <- f$summary_table$persistence_limited
  expect_equal(sum(cells(p, "persistence", "suffix") == "+"), sum(lim, na.rm = TRUE))
  p100 <- plot_dsp_summary(f, persistence_as = "percent")
  expect_equal(as.numeric(cells(p100, "persistence"))[1],
               round(100 * f$summary_table$persistence[1] / 60, 1))
})

test_that("sparklines share their scales", {
  p <- plot(fsp0, type = "summary")
  s <- attr(p, "dsp_layout")$sparklines
  slope <- sapply(split(s, s$row), function(z) c(coef(lm(y ~ dsp, z))[2], coef(lm(x ~ time, z))[2]))
  expect_equal(slope[1, ], rep(slope[1, 1], 3), ignore_attr = TRUE)
  expect_equal(slope[2, ], rep(slope[2, 1], 3), ignore_attr = TRUE)
  expect_equal(length(unique(s$row)), 3)
  expect_false(4 %in% s$row)
})

test_that("the figure draws the numerical table and can be saved", {
  p <- plot(fsp0, type = "summary", show_centroid = TRUE, show_mean_rank = TRUE, show_profile = TRUE,
            show_protected_area = TRUE, show_final_severity = TRUE, show_time_maximum = TRUE,
            color_by = "profile", title = "T", subtitle = "S")
  expect_s3_class(p, "ggplot")
  tab <- attr(p, "summary_table")
  expect_equal(as.data.frame(tab), as.data.frame(fsp0$summary_table))
  expect_equal(as.numeric(cells(p, "audpc")), round(tab$audpc, 1))
  expect_equal(as.numeric(cells(p, "max_suppression")), round(tab$max_suppression[1:3], 1))
  expect_equal(as.numeric(cells(p, "efficacy")[1:3]), round(tab$efficacy[1:3], 1))
  size <- attr(p, "figure_size")
  out <- tempfile(fileext = ".pdf")
  expect_no_warning(ggplot2::ggsave(out, p, width = size[[1]], height = size[[2]]))
  expect_gt(file.size(out), 0)
  expect_error(plot_dsp_summary(fsp0, show_centriod = TRUE), "Unknown argument")
  expect_error(plot_dsp_summary(fsp0, colors = c(foo = "red")), "named with")
})

test_that("ranking metrics and directions are configurable", {
  f <- fit(trial, rank_metrics = c("protected_area", "max_suppression", "persistence"))
  expect_false("rank_centroid" %in% names(f$ranking))
  expect_true("centroid" %in% names(f$classification))
  expect_equal(f$ranking$mean_rank,
               rowMeans(f$ranking[c("rank_protected_area", "rank_max_suppression", "rank_persistence")]))
  expect_error(fit(trial, rank_metrics = c("protected_area", "centroid")), "centroid")
  early <- fit(trial, rank_metrics = "centroid", rank_direction = c(centroid = "lower"))
  expect_equal(early$ranking$mean_rank, rank(early$summary$centroid))
  expect_equal(fsp0$ranking, {
    r <- rank_dsp(fsp0$summary)
    names(r)[names(r) == "average_rank"] <- "mean_rank"
    r[names(fsp0$ranking)]
  }, ignore_attr = TRUE)
  expect_s3_class(plot(fit(trial, rank_metrics = c("energy", "persistence")), type = "heatmap"), "ggplot")
})

test_that("environments are summarised one at a time and never pooled", {
  has_inference()
  two <- rbind(cbind(make_trial(seed = 1), site = "S1"), cbind(make_trial(seed = 2), site = "S2"))
  sep <- fit(two, environment = "site", by_environment = TRUE, block = "block", inference = "tukey")
  p <- plot(sep, type = "summary", environment = "S2")
  expect_s3_class(p, "ggplot")
  expect_equal(attr(p, "summary_table"), sep$S2$summary_table)
  expect_length(plot(sep, type = "summary"), 2)
  expect_equal(summary_dsp_table(sep, environment = "S1"), sep$S1$summary_table)
  expect_error(summary_dsp_table(sep), "choose one")
  expect_error(plot(sep, type = "summary", environment = "S3"), "must be one of")
  expect_equal(sep$S1$inference$outcomes$audpc$df_residual, 9)

  joint <- fit(two, environment = "site", block = "block", inference = "tukey")
  expect_match(joint$inference$outcomes$audpc$reason, "not pooled")
  expect_true(all(is.na(joint$summary_table$statistical_letters)))
  expect_equal(unique(joint$summary_table$curve_source), "smoothed")
  expect_error(plot(joint, type = "summary", curve_source = "observed"), "joint analysis")
  expect_s3_class(plot(joint, type = "summary"), "ggplot")
})

test_that("simulated datasets work and legacy calls keep their components", {
  dat <- simulate_dsp_data(seed = 123)
  f <- suppressMessages(suppressWarnings(functional_suppression_profiles(dat, reference = "Control", k = 2)))
  expect_true(all(is.na(f$summary_table$n_rep)))
  m <- dplyr::summarise(dplyr::group_by(dat, treatment, time), s = mean(severity), .groups = "drop")
  a <- sapply(split(m, m$treatment), function(z) trapz(z$time, z$s))
  expect_equal(f$summary_table$audpc, unname(a[f$summary_table$treatment]))
  for (t in c("dendrogram", "profiles", "heatmap", "rank")) expect_s3_class(plot(f, type = t), "ggplot")
  eq <- simulate_dsp_data(scenario = "equal_audpc", seed = 1)
  g <- suppressMessages(suppressWarnings(functional_suppression_profiles(
    eq, reference = "Control", block = "rep", plot_id = "plot_id", k = 3)))
  expect_lt(diff(range(g$summary_table$efficacy, na.rm = TRUE)), 5)
  expect_s3_class(plot(g, type = "summary"), "ggplot")
})

test_that("long treatment names get a column wide enough", {
  w <- r4pde:::.dsp_text_width
  expect_equal(w(c("A", "A much longer name"), 10, "bold"), w("A much longer name", 10, "bold"))
  d <- trial
  d$trt[d$trt == "A"] <- "Bixafen + prothioconazole + trifloxystrobin"
  p <- plot(fit(d, block = "block"), type = "summary")
  lay <- attr(p, "dsp_layout")
  name <- lay$cells$label[lay$cells$column == "treatment" & lay$cells$row == 1]
  expect_match(name, "\n")
  expect_gte(lay$right[["treatment"]] + 1e-8, w(name, 10.5, "bold"))
  z <- lay$cells[lay$cells$column == "efficacy" & lay$cells$part == "value", ]
  left <- z$x - vapply(z$label, w, 0, size = 10.5, face = "bold")
  expect_true(all(left > lay$right[["treatment"]]))
})

test_that("the reference label, heading and caption can be adapted to a manuscript", {
  p <- plot(fsp0, type = "summary", show_centroid = TRUE, caption = NULL)
  expect_null(p$labels$caption)
  expect_true("Efficacy (%)" %in% cells(p, "efficacy", "heading"))
  expect_length(cells(p, "centroid"), 3)
  expect_match(attr(p, "caption"), "mean time of positive suppression, weighted by its magnitude")
  expect_no_match(attr(plot(fsp0, type = "summary"), "caption"), "Centroid")
  expect_match(attr(p, "caption"), "plus sign (+) after persistence", fixed = TRUE)
  with_cap <- plot(fsp0, type = "summary", show_centroid = TRUE)
  expect_equal(gsub("\\s+", " ", with_cap$labels$caption), attr(p, "caption"))
  expect_lt(attr(p, "figure_size")[["height"]], attr(with_cap, "figure_size")[["height"]])
  expect_equal(plot(fsp0, type = "summary", caption = "Mine")$labels$caption, "Mine")

  d <- trial
  d$trt[d$trt == "Untreated"] <- "Control"
  f <- fit(d, block = "block", reference = "Control")
  p <- plot(f, type = "summary")
  expect_equal(unname(cells(p, "treatment"))[4], "Untreated")
  expect_match(attr(p, "caption"), "relative to Untreated")
  expect_equal(attr(p, "summary_table")$treatment[4], "Control")
  p <- plot(f, type = "summary", reference_label = "Check")
  expect_equal(unname(cells(p, "treatment"))[4], "Check")
  f <- fit(trial, block = "block", reference = "C")
  expect_equal(unname(cells(plot(f, type = "summary"), "treatment"))[4], "C")
})
