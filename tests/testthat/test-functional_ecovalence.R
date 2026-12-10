# Functional ecovalence and FPCA of genotype-by-environment curves

sim_eco_data <- function(seed = 11, n_env = 6) {
  set.seed(seed)
  geno <- paste0("G", 1:4)
  env <- paste0("E", seq_len(n_env))
  d <- expand.grid(geno = geno, env = env, time = seq(0, 60, by = 6),
                   stringsAsFactors = FALSE)
  g_eff <- stats::setNames(c(-1.5, -0.5, 0.5, 1.5), geno)
  e_eff <- stats::setNames(stats::rnorm(n_env, 0, 0.6), env)
  # G4 interacts strongly with environments, G1 hardly at all
  ge_sd <- stats::setNames(c(0.05, 0.3, 0.3, 1.2), geno)
  key <- unique(paste(d$geno, d$env))
  ge <- stats::setNames(stats::rnorm(length(key), 0, ge_sd[sub(" .*", "", key)]), key)
  eta <- -3.5 + g_eff[d$geno] + e_eff[d$env] + ge[paste(d$geno, d$env)] + 0.12 * (d$time - 30)
  mu <- stats::plogis(eta)
  d$y <- stats::rbeta(nrow(d), mu * 60, (1 - mu) * 60)
  d
}

fit_eco <- function(d, ...) {
  suppressWarnings(functional_curves(
    data = d, time = "time", response = "y", treatment = "geno",
    environment = "env", show_progress = FALSE, family_try = "quasibinomial", ...
  ))
}

test_that(".fc_ge_interaction: lm and means agree on balanced data and rows/cols sum to zero", {
  set.seed(2)
  cv <- expand.grid(geno = paste0("G", 1:3), env = paste0("E", 1:4), time = 1:5,
                    stringsAsFactors = FALSE)
  cv$eta <- stats::rnorm(nrow(cv))
  cv$mu <- stats::plogis(cv$eta)
  a <- r4pde:::.fc_ge_interaction(tibble::as_tibble(cv), "link", "lm")
  b <- r4pde:::.fc_ge_interaction(tibble::as_tibble(cv), "link", "means")
  expect_equal(a$r, b$r, tolerance = 1e-10)
  sums_g <- tapply(a$r, list(a$time, a$geno), sum)
  sums_e <- tapply(a$r, list(a$time, a$env), sum)
  expect_true(all(abs(sums_g) < 1e-10))
  expect_true(all(abs(sums_e) < 1e-10))
})

test_that("functional_ecovalence returns Wricke-type metrics and ranks the interactive genotype last", {
  fc <- fit_eco(sim_eco_data(), env_smooth = TRUE, ge_term = "smooth", k_ge = 4)
  eco <- functional_ecovalence(fc)
  expect_s3_class(eco, "tbl_df")
  expect_named(eco, c("geno", "n_env", "W", "W_mean", "W_share"))
  expect_equal(nrow(eco), 4)
  expect_equal(sum(eco$W_share), 1, tolerance = 1e-8)
  expect_equal(eco$W_mean, eco$W / eco$n_env)
  expect_true(all(eco$W >= 0))
  expect_identical(eco$geno[nrow(eco)], "G4")
  expect_identical(attr(eco, "scale"), "link")

  # Hand calculation as in the nFI paper: per-time lm(eta ~ geno + env) residuals
  cv <- suppressWarnings(functional_instability(fc, return_curves = TRUE))$curves
  trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  hand <- cv |>
    dplyr::group_by(time) |>
    dplyr::mutate(r = residuals(lm(eta ~ geno + env))) |>
    dplyr::group_by(geno, env) |>
    dplyr::summarise(W = trapz(time, r^2), .groups = "drop") |>
    dplyr::group_by(geno) |>
    dplyr::summarise(FW = mean(W), .groups = "drop")
  m <- dplyr::left_join(eco, hand, by = "geno")
  expect_equal(m$W_mean, m$FW, tolerance = 1e-8)

  out <- functional_ecovalence(fc, return_curves = TRUE, scale = "response", method = "means")
  expect_named(out, c("metrics", "curves", "by_env"))
  expect_true(all(c("geno", "env", "time", "mu", "eta", "r") %in% names(out$curves)))
  expect_equal(nrow(out$by_env), 4 * 6)
})

test_that("functional_ecovalence warns without a G x E term and errors without environment", {
  d <- sim_eco_data()
  fc0 <- fit_eco(d)
  expect_warning(eco0 <- functional_ecovalence(fc0), "no genotype-by-environment term")
  expect_true(all(eco0$W < 1e-6))
  fc_noenv <- suppressWarnings(functional_curves(
    d, time = "time", response = "y", treatment = "geno",
    show_progress = FALSE, family_try = "quasibinomial"))
  expect_error(functional_ecovalence(fc_noenv), "needs a `functional_curves\\(\\)` fit with an `environment`")
  expect_error(functional_ecovalence(list()), "must be a `functional_curves\\(\\)` object")
})

test_that("functional_pca level = 'ge' and 'interaction' decompose G x E curves", {
  fc <- fit_eco(sim_eco_data(), env_smooth = TRUE, ge_term = "smooth", k_ge = 4)

  p_trt <- functional_pca(fc)
  expect_equal(nrow(p_trt$scores), 4)
  expect_identical(p_trt$settings$level, "treatment")

  p_ge <- functional_pca(fc, level = "ge", var_explained = 0.99)
  expect_s3_class(p_ge, "r4pde_functional_pca")
  expect_equal(nrow(p_ge$scores), 4 * 6)
  expect_true(all(c("curve_id", "geno", "env") %in% names(p_ge$curve_info)))
  expect_identical(p_ge$settings$curve_scale, "response")
  expect_equal(length(unique(p_ge$eigenfunctions$time)), length(fc$grid))

  # same curves as functional_instability() on the same grid
  cv <- r4pde:::.fc_ge_curves(fc, time_grid = fc$grid)
  inp <- p_ge$input_curves |> dplyr::filter(curve_id == "G1|E1")
  ref <- cv |> dplyr::filter(geno == "G1", env == "E1")
  expect_equal(inp$fitted, ref$mu, tolerance = 1e-10)

  p_int <- functional_pca(fc, level = "interaction", n_components = 2)
  expect_identical(p_int$settings$curve_scale, "link")
  expect_equal(nrow(p_int$scores), 4 * 6)
  # interaction curves are centred, so the mean curve is ~0
  expect_lt(max(abs(p_int$mean_curve$mean)), 1e-8)
  # the interactive genotype has the largest scores
  sc <- dplyr::left_join(p_int$curve_info, p_int$scores, by = "curve_id")
  ss <- tapply(sc$FPC1^2 + sc$FPC2^2, sc$geno, sum)
  expect_identical(names(which.max(ss)), "G4")

  expect_s3_class(plot(p_int, type = "scores"), "ggplot")
  expect_s3_class(functional_pca_clusters(p_ge, k = 2), "tbl_df")
  expect_error(functional_pca(fc, curve_scale = "link"), "only available")
})

test_that("functional_pca level = 'interaction' errors without G x E variation", {
  fc0 <- fit_eco(sim_eco_data())
  expect_error(suppressWarnings(functional_pca(fc0, level = "interaction")), "no variation")
})
