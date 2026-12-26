# STEP 1. Recreates Tables 2-6 and S3-S5, Figure 1 and the numbers quoted in the text.
#
# How to run: open this folder in RStudio (Session > Set Working Directory >
# To Source File Location) and type
#     source("1_run_everything.R")
#
# Everything is computed from the start. A results folder from an earlier run is not used and
# not deleted: it is renamed to results_old_<date and time>.
# If a run was interrupted, continue it with
#     resume <- TRUE; source("1_run_everything.R")
# The timing tables S1 and S2 are separate: see 3_run_timing_optional.R.

local({
  if (!file.exists("1_run_everything.R") || !file.exists("R/calibration_function_q.R"))
    stop("The working directory is ", getwd(), ". It must be the folder that contains 1_run_everything.R.")
  resume <- exists("resume", envir = globalenv()) && isTRUE(get("resume", envir = globalenv()))

  for (p in c("survey", "lpSolve"))
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")

  if (dir.exists("results") && !resume) {
    old <- format(Sys.time(), "results_old_%Y%m%d_%H%M%S")
    if (!file.rename("results", old)) stop("Could not rename the old results folder. Close any open file in it and try again.")
    cat("The earlier results folder was renamed to", old, "\n")
  }
  for (f in c("results/q1", "results/tables", "results/log")) dir.create(f, recursive = TRUE, showWarnings = FALSE)

  rs <- file.path(R.home("bin"), "Rscript")
  t0 <- Sys.time(); k <- 0; total <- 20
  step <- function(name, args, out = NULL) {
    k <<- k + 1
    done <- file.path("results/log", paste0(name, ".done"))
    if (resume && file.exists(done)) { cat(sprintf("[%2d/%d] %s: already done\n", k, total, name)); return(invisible()) }
    cat(sprintf("[%2d/%d] %s  %s\n", k, total, format(Sys.time(), "%H:%M"), name)); flush.console()
    if (is.null(out)) out <- file.path("results/log", paste0(name, ".txt"))
    if (system2(rs, args, stdout = out) != 0) stop("Step '", name, "' failed. See the message above and ", out, call. = FALSE)
    file.create(done); invisible()
  }
  q1 <- function(f) file.path("results/q1", f)

  # Section 2.5
  step("Table_2", "scripts/q1_examples.R", q1("examples.txt"))
  step("Figure_1", "scripts/figure1.R")
  # Section 7
  step("Census_of_Agriculture", c("scripts/q1_agcensus.R", 5000), q1("agcensus.txt"))
  # Section 6 and S4: population 1 is the one in the tables, 2-5 are for Section S4.3
  for (s in 1:5) step(paste0("Simulation_population_", s),
                      c("scripts/q1_run_qchoice.R", s, q1(sprintf("qchoice_pop%d.rds", s)), 1000, if (s == 1) 1 else 0))
  step("Tables_3_4_S3_S4_S5", "scripts/q1_qchoice_latex.R")
  step("Details_population_1", c("scripts/q1_qchoice_tables.R", q1("qchoice_pop1.rds")), q1("qchoice_pop1.txt"))
  step("Section_S4.3_summary", "scripts/q1_qchoice_summary.R", q1("qchoice_summary.txt"))
  # Sections S4.2 and S4.3: heavy tail of z4
  for (s in 1:5) step(paste0("Top_ten_units_population_", s),
                      c("scripts/q1_sens_pop.R", s, q1(sprintf("sens_pop%d.rds", s))), q1(sprintf("sens_pop%d.txt", s)))
  step("Section_S4.2_S4.3_top_ten", "scripts/q1_sens_summary.R", q1("sens_summary.txt"))
  step("Section_S4.2_coverage", "scripts/s42_coverage.R", q1("s42_coverage.txt"))
  # Sections 6.2 and S3
  step("Asymptotic_standard_deviations", "scripts/q1_pop_var.R", q1("pop_var.txt"))
  step("Newton_step_count", "scripts/q1_step_count.R", q1("step_count.txt"))

  # one clearly named file per table
  tab <- c(Table_2 = "example_latex_rows", Table_3 = "qchoice_latex_rmse", Table_4 = "qchoice_latex_coverage",
           Table_5 = "agcensus_latex_sample", Table_6 = "agcensus_latex_sim", Table_S3 = "qchoice_latex_bias",
           Table_S4 = "qchoice_latex_ratio", Table_S5 = "qchoice_latex_weights")
  ok <- file.copy(q1(paste0(tab, ".txt")), file.path("results/tables", paste0(names(tab), ".txt")), overwrite = TRUE)
  stopifnot(ok)
  cat(sprintf("\nALL DONE in %.0f minutes. Your tables are in results/tables/.\nNext: source(\"2_compare_with_paper.R\")\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
})
