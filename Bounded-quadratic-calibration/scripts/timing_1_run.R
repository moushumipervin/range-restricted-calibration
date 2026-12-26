# Tables S1 and S2, part 1 of 3: run all solvers on 1,000 samples per gamma (q_i = 1)
# and time them on the first 50. Run from the main folder (see 3_run_timing_optional.R).

source("R/packages.R") 
source("R/config.R")
source("R/generate_population.R")
source("R/calibration_function_q.R")


if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
}

results <- lapply(gammas, function(g) {run_design(
    g,
    n = main_n,
    lo = main_lo,
    up = main_up,
    B = main_B,
    time_R = main_time_R,
    time_reps = main_time_reps
  )
})
names(results) <- paste0("gamma=", gammas)

dir.create("results_timing", showWarnings = FALSE, recursive = TRUE)
saveRDS(results, "results_timing/all_results.rds")

message("Main simulation completed.")
