# The twenty-unit example of Section 2 (Table 2 and Figure 1), recomputed with the repository solvers.
# Run from the repository root:  Rscript scripts/q1_examples.R

suppressPackageStartupMessages({library(survey); library(lpSolve)})
source("R/config.R"); MAX_ITER <- 1000
Q_CHOICE <- "one"
source("R/calibration_function_q.R")
# helper defined in R/generate_population.R; repeated here so that the population is not generated
if (!exists("cal_residual")) cal_residual <- function(X, b, w) max(abs(as.vector(crossprod(X, w)) - b)) / (nrow(X) + max(abs(b)))
options(digits = 6, width = 130)

i  <- 1:20
xs <- exp((2 * i - 1) / 20)
X  <- cbind(1, xs); d <- rep(1, 20); q <- rep(1, 20)
Tx <- c(20, sum(xs) + 18)
lo <- 0.5; up <- 2
y  <- 1 + 2 * xs + sin(pi * (2 * i - 1) / 20)

w_greg  <- fit_l2(X, Tx, d, q)
w_newt  <- huber_newton_q(X, Tx, d, q, lo * d, up * d, tol = 1e-12)
des     <- svydesign(ids = ~1, weights = ~d, data = data.frame(xs = xs, d = d))
w_logit <- weights(calibrate(des, ~xs, population = c(`(Intercept)` = Tx[1], xs = Tx[2]), calfun = "logit",
                             bounds = c(lo, up), epsilon = 1e-12, maxit = 500))
W <- rbind(GREG = w_greg, "Truncated GREG" = pmin(up * d, pmax(lo * d, w_greg)),
           ET = fit_entropy_unbounded(X, Tx, d, "ET", tol = 1e-12), EL = fit_entropy_unbounded(X, Tx, d, "PEL", tol = 1e-12),
           Logit = w_logit, "Bounded $L_2$" = as.numeric(w_newt))
sel <- c(1:6, 19, 20)
err <- as.vector(Tx[2] - W %*% xs) / 20; est <- as.vector(W %*% y) / 20
rows <- sprintf("%s & %s & %s & %.3f\\\\", rownames(W), apply(W[, sel], 1, function(v) paste(sprintf("%.3f", v), collapse = " & ")),
                ifelse(abs(err) < 1e-8, "0", sprintf("%.3f", err)), est)
cat("Rows of Table 2:\n", paste(rows, collapse = "\n"), "\n", sep = "")
writeLines(rows, "results/q1/example_latex_rows.txt")

# agreement of the solvers for bounded L2 calibration, and the refitted multiplier
f_irls <- irls_huber_q(X, Tx, d, q, lo * d, up * d, tol = 1e-12)
w_surv <- fit_survey_cal(X, Tx, d, method = "linear", bounds = c(lo, up), q = q)
free   <- w_newt > lo * d + 1e-9 & w_newt < up * d - 1e-9
lam_H  <- as.vector(qr.solve(X[free, ], (q * (w_newt - d))[free]))
cat(sprintf("max |Newton - IRLS| = %.1e; max |Newton - survey| = %.1e; refitted multiplier (%.4f, %.4f)\n",
            max(abs(w_newt - f_irls$w)), max(abs(w_newt - w_surv)), lam_H[1], lam_H[2]))
cat("units at the lower limit:", which(abs(w_newt - lo * d) < 1e-9), "; at the upper limit:", which(abs(w_newt - up * d) < 1e-9), "\n")
