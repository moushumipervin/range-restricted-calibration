# Why do survey::calibrate, OSQP and the primal active-set method fail on some samples? (Section S3)
# Run after timing_1_run.R.
repo <- "."   # run from the repository root
suppressPackageStartupMessages({library(survey); library(quadprog); library(osqp); library(Matrix); library(lpSolve); library(bench)})
source(file.path(repo, "R/config.R")); source(file.path(repo, "R/generate_population.R"))
Q_CHOICE <- "one"; source("R/calibration_function_q.R")
for (g in c(0.5, 1)) {
  r <- readRDS("results_timing/all_results.rds")[[paste0("gamma=", g)]]; pi_pop <- make_pi(g, 500)
  for (m in c("Linear", "OSQP", "Primal_AS")) {
    bad <- r$rep[r$method == m & !r$ok]; if (!length(bad)) next
    msgs <- character(0)
    for (mi in c(100, 1000)) {
      MAX_ITER <- mi
      res <- sapply(bad, function(rr) {
        set.seed(5000 + rr); S <- which(rbinom(N, 1, pi_pop) == 1)
        X <- X_pop[S, , drop = FALSE]; d <- 1 / pi_pop[S]; q <- make_q(d); lower <- 0.5 * d; upper <- 2.5 * d; ns <- length(d)
        wref <- quadprog::solve.QP(Dmat = diag(q), dvec = q * d, Amat = cbind(X, diag(ns), -diag(ns)), bvec = c(b, lower, -upper), meq = ncol(X))$solution
        nclip <- sum(wref <= lower + 1e-7 * d | wref >= upper - 1e-7 * d)
        out <- tryCatch({
          w <- switch(m,
            Linear = withCallingHandlers(fit_survey_cal(X, b, d, method = "linear", bounds = c(0.5, 2.5), q = q),
                                         warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }),
            OSQP = { A <- rbind(Matrix::Matrix(t(X), sparse = TRUE), Matrix::Diagonal(ns))
                     f <- osqp::solve_osqp(P = Matrix::Diagonal(ns, x = q), q = -q * d, A = A, l = c(b, lower), u = c(b, upper),
                          pars = osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-8, eps_rel = 1e-8, max_iter = 20000L, polish = TRUE, adaptive_rho_interval = 50L))
                     if (!grepl("^solved", tolower(as.character(f$info$status)))) stop(f$info$status)
                     if (cal_residual(X, b, f$x) >= CAL_TOL) stop(sprintf("resid %.1e", cal_residual(X, b, f$x)))
                     bv <- max(c((lower - f$x) / d, (f$x - upper) / d, 0)); if (bv > BOUND_TOL) stop(sprintf("bound viol %.1e", bv))
                     f$x },
            Primal_AS = { f <- box_active_set(X, b, d, q, lower, upper); if (!identical(f$status, "ok")) stop(f$status); f$w })
          sprintf("ok(dw=%.0e)", max(abs(w - wref)))
        }, error = function(e) substr(conditionMessage(e), 1, 60))
        paste0(out, " [clipped ", nclip, "/", ns, "]")
      })
      cat(sprintf("\ngamma=%s %s MAX_ITER=%d: %d failing reps\n", g, m, mi, length(bad))); print(table(sub(" \\[.*", "", sub("dw=.*\\)", "", res))))
      cat("  clipped units in these samples:", paste(range(as.integer(sub(".*clipped (\\d+)/.*", "\\1", res))), collapse = "-"), "\n")
    }
    if (length(msgs)) { cat("  survey warnings:\n"); print(head(table(sub("eps=.* in", "eps=.. in", msgs)), 5)) }
  }
}
