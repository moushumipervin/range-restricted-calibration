# STEP 3 (optional). Tables S1 and S2: computing times and numerical checks of the solvers.
# Run it on the computer named in the paper, plugged in, with all other programs closed:
#     source("3_run_timing_optional.R")
#
# Times differ from run to run, so Table S1 is never reproduced digit by digit. The iteration
# counts and success rates of Tables S1 and S2 should agree with the paper when the same
# osqp version (0.6.0.8) is used.

if (!file.exists("R/calibration_function_q.R")) stop("Set the working directory to the folder that contains this file.")
if (dir.exists("results_timing")) {
  old_timing <- format(Sys.time(), "results_timing_old_%Y%m%d_%H%M%S")
  if (!file.rename("results_timing", old_timing)) stop("Could not rename the old results_timing folder.")
}
source("scripts/timing_1_run.R")       # all solvers on 3,000 samples
source("scripts/timing_2_retime.R")    # final times: warm-up, then the gammas in turn
source("scripts/timing_3_tables.R")    # Table_S1.tex, Table_S2.tex, computer_and_versions.txt
capture.output(source("scripts/q1_diag_fail.R"), file = "results_timing/why_solvers_failed.txt")
message("Done. See the folder results_timing/.")
