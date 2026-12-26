# Range-restricted calibration weighting

R code for the simulation study and the application in "Range-restricted calibration weighting: the
choice of distance and the sampling design" (Mst Moushumi Pervin and Jae Kwang Kim). The folder contains code and data only. All results are created by running it.

## How to run

You need R 4.1 or later. Open the folder in RStudio, set the working directory to it
(Session > Set Working Directory > To Source File Location, with `1_run_everything.R` open), and type:

```r
source("1_run_everything.R")       # creates the tables from the start
source("2_compare_with_paper.R")   # compares them with the numbers printed in the paper
```

Do not run the files in `scripts/` line by line. `1_run_everything.R` calls them with the settings
they need.

The computing times are a separate, optional step:

```r
source("3_run_timing_optional.R")  # Tables S1 and S2; close all other programs first
```

If step 1 is interrupted, continue with `resume <- TRUE; source("1_run_everything.R")`. Otherwise it
always starts from nothing. An older `results` folder is renamed, never reused or deleted.

## Which file is which table

| In the paper | Your result | Made by |
|---|---|---|
| Table 2 | `results/tables/Table_2.txt` | `scripts/q1_examples.R` |
| Figure 1 | `results/tables/Figure_1.pdf` | `scripts/figure1.R` |
| Table 3 (RMSE) | `results/tables/Table_3.txt` | `scripts/q1_run_qchoice.R`, `q1_qchoice_latex.R` |
| Table 4 (intervals) | `results/tables/Table_4.txt` | same |
| Tables 5 and 6 (Census of Agriculture) | `results/tables/Table_5.txt`, `Table_6.txt` | `scripts/q1_agcensus.R` |
| Tables S3, S4, S5 | `results/tables/Table_S3.txt`, `Table_S4.txt`, `Table_S5.txt` | same as Table 3 |
| Tables S1 and S2 (computing time, checks) | `results_timing/Table_S1.tex`, `Table_S2.tex` | `scripts/timing_1_run.R`, `timing_2_retime.R`, `timing_3_tables.R` |

The table files hold the LaTeX rows. Table 1 and Figure 2 contain no computed results.

Numbers quoted in the text:

| Section | File |
|---|---|
| 6.2, asymptotic standard deviations | `results/q1/qchoice_pop1.txt`, `pop_var.txt` |
| 6.3, coverage with free-unit residuals | `results/q1/qchoice_pop1.txt` |
| 7 | `results/q1/agcensus.txt` |
| S3, share of full Newton steps | `results/q1/step_count.txt` |
| S3, solver failures | `results_timing/why_solvers_failed.txt` |
| S4.2 | `results/q1/sens_summary.txt`, `s42_coverage.txt` |
| S4.3 | `results/q1/qchoice_summary.txt`, `sens_summary.txt` |

## Folders

- `R/`: settings (`config.R`), the finite population (`generate_population.R`, seed 1), and all
  calibration methods (`calibration_function_q.R`).
- `scripts/`: one script per task, called by the numbered files.
- `data/agpop.RData`: the data set `agpop` of the R package SDAResources, version 0.1.1
  (Lu and Lohr, GPL-2 | GPL-3).
- `paper_tables/`: the numbers printed in the paper. Only step 2 reads them.

## Notes

- Samples use fixed seeds, so the tables other than S1 and S2 should be the same on every computer
  up to rounding in the last digit.
- Tables S1 and S2 in the paper were made with R 4.2.2 and osqp 0.6.0.8, using the option names
  in this code (`polish = TRUE`, `adaptive_rho_interval = 50L`). osqp 1.0.0 still accepts `polish`, with a
  deprecation message.
- With q_i = 1, `survey::calibrate` does not converge on 12 samples at gamma = 0.5 and 31 at gamma = 1.
- 
## License

The code is released under the MIT License (see `LICENSE`). The data file
`data/agpop.RData` comes from the R package SDAResources and stays under its
own license, GPL-2 | GPL-3 (see `data/LICENSE`).
