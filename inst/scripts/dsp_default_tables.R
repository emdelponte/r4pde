# Example output tables for the default scenarios of simulate_dsp_data().
# Research script, not part of the package API.
#
#   source(system.file("scripts", "dsp_default_tables.R", package = "r4pde"))
#   tabs <- make_dsp_default_tables(out_dir = "tables")

make_dsp_default_tables <- function(out_dir = tempdir(), seed = 123) {
  runs <- list(
    equal_audpc = r4pde::simulate_dsp_data(scenario = "equal_audpc", return_truth = TRUE, seed = seed),
    equal_audpc_final = r4pde::simulate_dsp_data(scenario = "equal_audpc", equal_final = TRUE,
                                                 return_truth = TRUE, seed = seed),
    single_application = r4pde::simulate_dsp_data(scenario = "single_application",
                                                  return_truth = TRUE, seed = seed),
    multiple_applications = r4pde::simulate_dsp_data(scenario = "multiple_applications",
                                                     return_truth = TRUE, seed = seed),
    legacy = r4pde::simulate_dsp_data(return_truth = TRUE, seed = seed)
  )
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  tabs <- list(
    truth_metrics = do.call(rbind, lapply(names(runs), function(n)
      cbind(scenario = n, as.data.frame(runs[[n]]$truth_metrics)))),
    sampled_truth_metrics = do.call(rbind, lapply(names(runs), function(n)
      cbind(scenario = n, as.data.frame(runs[[n]]$sampled_truth_metrics)))),
    calibration = do.call(rbind, lapply(names(runs), function(n)
      cbind(scenario = n, as.data.frame(runs[[n]]$diagnostics$calibration)))),
    checks = do.call(rbind, lapply(names(runs), function(n) {
      ck <- as.data.frame(runs[[n]]$diagnostics$checks)
      ck$n_applications_by_treatment <- NULL
      cbind(scenario = n, ck)
    }))
  )
  for (nm in names(tabs)) {
    utils::write.csv(tabs[[nm]], file.path(out_dir, paste0("dsp_", nm, ".csv")), row.names = FALSE)
  }
  invisible(tabs)
}
