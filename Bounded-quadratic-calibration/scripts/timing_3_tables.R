# Tables S1 and S2, part 3 of 3: write the tables from the saved results.
# Run from the main folder after timing_1_run.R and timing_2_retime.R.
source("R/packages.R"); source("R/config.R")
source("R/generate_population.R"); source("R/calibration_function_q.R")

results_file <- "results_timing/all_results.rds"
if (!file.exists(results_file)) {
  stop("Main results not found. Run scripts/timing_1_run.R first.")
}
results <- readRDS(results_file)

# Table S1: Computational time
tm <- time_table_main(results)
print(tm, row.names = FALSE)
to_latex_rows(tm)
time_table_tex(results, "results_timing/Table_S1.tex")

# Table S2: Computational checks
tc <- time_table_checks(results)
print(tc, digits = 3, row.names = FALSE)
time_checks_tex(results, "results_timing/Table_S2.tex")

# Save environment information (computer, R and package versions)
if (exists("env_info", mode = "function", inherits = TRUE)) {
  capture.output(
    str(env_info()),
    file = "results_timing/computer_and_versions.txt"
  )
} else {
  warning("env_info() is not defined in the sourced project code.")
}

message("Tables S1 and S2 written to results_timing/.")
