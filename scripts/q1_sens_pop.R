# Sensitivity to the finite-population draw, with the generator and solvers of the repository.
# Usage: Rscript scripts/q1_sens_pop.R <pop_seed> <outfile>
a <- commandArgs(trailingOnly = TRUE); pop_seed <- as.integer(a[1]); outfile <- a[2]
repo <- "."   # run from the repository root
source(file.path(repo, "R/config.R")); MAX_ITER <- 1000
gp <- readLines(file.path(repo, "R/generate_population.R"))
stopifnot(sum(gp == "set.seed(1)") == 1); gp[gp == "set.seed(1)"] <- sprintf("set.seed(%d)", pop_seed)
eval(parse(text = gp))
Q_CHOICE <- "one"; source("R/calibration_function_q.R")
top10 <- order(z4, decreasing = TRUE)[1:10]
run_lean <- function(gamma, B = 1000, lo = 0.5, up = 2.5, seed0 = 5000) {
  pi_pop <- make_pi(gamma, 500); out <- vector("list", B)
  for (r in 1:B) {
    set.seed(seed0 + r)
    S <- which(rbinom(N, 1, pi_pop) == 1)
    X <- X_pop[S, , drop = FALSE]; d <- 1 / pi_pop[S]; Y <- Y_pop[S, , drop = FALSE]; ns <- length(d)
    sol <- list(HT = function() d,
                GREG = function() fit_l2(X, b, d, rep(1, ns)),
                GREG_chisq = function() fit_l2(X, b, d, 1 / d),
                NonNeg = function() huber_newton_q(X, b, d, rep(1, ns), 1e-3 * d, rep(Inf, ns)),
                ET_box = function() fit_et_box(X, b, d, lo, up),
                Huber = function() huber_newton_q(X, b, d, rep(1, ns), lo * d, up * d),
                Huber_chisq = function() huber_newton_q(X, b, d, 1 / d, lo * d, up * d))
    out[[r]] <- do.call(rbind, lapply(names(sol), function(m) {
      w <- tryCatch(as.numeric(sol[[m]]()), error = function(e) NULL)
      ok <- !is.null(w) && all(is.finite(w)) && (m == "HT" || cal_residual(X, b, w) < CAL_TOL)
      est <- if (ok) colSums(Y * w) / N - truth else c(NA, NA)
      data.frame(rep = r, method = m, ok = ok, ntop = sum(S %in% top10), neg = if (ok) any(w < 0) else NA,
                 clipped = if (ok && m %in% c("Huber", "Huber_chisq")) mean(w <= lo * d * (1 + 1e-6) | w >= up * d * (1 - 1e-6)) else NA,
                 Linear = est[1], Nonlinear = est[2])
    }))
  }
  cbind(gamma = gamma, do.call(rbind, out))
}
res <- do.call(rbind, lapply(c(0, 0.5, 1), run_lean))
saveRDS(list(seed = pop_seed, res = res), outfile)
rm <- function(x) sqrt(mean(x^2))
cat(sprintf("\n=== population seed %d ===\n", pop_seed))
for (g in c(0, 0.5, 1)) {
  z <- res[res$gamma == g, ]
  ok_all <- Reduce(intersect, lapply(unique(z$method), function(m) z$rep[z$method == m & z$ok]))
  z <- z[z$rep %in% ok_all, ]
  r2 <- tapply(z$Nonlinear, z$method, rm); r1 <- tapply(z$Linear, z$method, rm); bi <- tapply(z$Nonlinear, z$method, mean)
  cat(sprintf("gamma=%s (n ok %d)\n", g, length(ok_all)))
  print(round(rbind(RMSE_Y1 = r1, RMSE_Y2 = r2, bias_Y2 = bi, ratio_Y2_vs_GREG = r2 / r2["GREG"],
                    pct_samples_neg = 100 * tapply(z$neg, z$method, mean), mean_pct_clipped = 100 * tapply(z$clipped, z$method, mean)), 4))
  if (g == 0) {
    gz <- z[z$method == "GREG", ]; grp <- cut(gz$ntop, c(-1, 0, 1, 99), labels = c("0", "1", "2+"))
    cat("GREG error for Y2 by number of top-10 z4 units in the sample (n, mean):\n"); print(rbind(n = table(grp), mean = round(tapply(gz$Nonlinear, grp, mean), 4)))
    hz <- z[z$method == "HT", ]; cat("HT error for Y2, same grouping:\n"); print(round(tapply(hz$Nonlinear, grp, mean), 4))
  }
}
