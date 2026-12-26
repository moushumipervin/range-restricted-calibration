# Choice of q_i, with and without an Isaki-Fuller design (Section 6).
#
# The populations, inclusion probabilities and samples are those of the main simulation.
# Four outcomes: the linear and the nonlinear mean function, each with
#   (a) homoscedastic errors, model variance q_i = 1 (Y1 and Y2 of the main simulation), and
#   (b) errors with standard deviation proportional to pi_i, i.e. model variance
#       q_i proportional to pi_i^2 = d_i^{-2}.  Then pi_i is proportional to sqrt(q_i), the
#       design that minimizes the anticipated variance (Isaki and Fuller, 1982).
# The errors in (b) are those in (a) times pi_i / sqrt(mean(pi^2)), so that the average error
# variance is the same.  At gamma = 0 (a) and (b) coincide.
# Four distances: q_i = 1, 1/d_i (chi-square), 1/d_i^2 and 1/{d_i (d_i - 1)}, the distance that
# minimizes V_N under Poisson sampling (Andersson and Thorburn, 2005).
#
# Usage: Rscript scripts/q1_run_qchoice.R <pop_seed> <outfile> [B = 1000] [survey = 0|1]
a <- commandArgs(trailingOnly = TRUE)
pop_seed <- as.integer(a[1]); outfile <- a[2]
B <- if (length(a) >= 3) as.integer(a[3]) else 1000L
do_survey <- length(a) >= 4 && a[4] == "1"
suppressPackageStartupMessages({library(survey); library(lpSolve)})
source("R/config.R"); MAX_ITER <- 1000
gp <- readLines("R/generate_population.R")
stopifnot(sum(gp == "set.seed(1)") == 1); gp[gp == "set.seed(1)"] <- sprintf("set.seed(%d)", pop_seed)
eval(parse(text = gp))
Q_CHOICE <- "one"; source("R/calibration_function_q.R")
lo <- 0.5; up <- 2.5
qfun <- list(one = function(d) rep(1, length(d)), chisq = function(d) 1 / d, inv2 = function(d) 1 / d^2, opt = function(d) 1 / (d * (d - 1)))

mean1 <- lin
mean2 <- lin + 0.5 * (z4^2 - mean(z4^2)) + 0.4 * (z2 * z3) + 0.3 * (z1 * z2 * z4)
eps   <- Y_pop - cbind(mean1, mean2)

VN <- function(pi, q, y) {                      # Theorem 2, Poisson sampling
  w <- pi / q; be <- solve(crossprod(X_pop, w * X_pop), crossprod(X_pop, w * y))
  sum((1 - pi) / pi * (y - as.vector(X_pop %*% be))^2) / N^2
}

run <- function(gamma, seed0 = 5000) {
  pi_pop <- make_pi(gamma, 500)
  sc <- pi_pop / sqrt(mean(pi_pop^2))
  Y4 <- cbind(Y_pop, mean1 + sc * eps[, 1], mean2 + sc * eps[, 2])
  colnames(Y4) <- c("lin_hom", "nonlin_hom", "lin_IF", "nonlin_IF")
  tru <- colMeans(Y4)
  est <- wts <- vector("list", B)
  for (r in 1:B) {
    set.seed(seed0 + r)
    S <- which(rbinom(N, 1, pi_pop) == 1)
    X <- X_pop[S, , drop = FALSE]; d <- 1 / pi_pop[S]; Y <- Y4[S, ]; n <- length(d)
    sol <- list(HT = function() d, Hajek = function() d * N / sum(d),
                ET = function() fit_entropy_unbounded(X, b, d, "ET"),
                EL = function() fit_entropy_unbounded(X, b, d, "PEL"),
                ET_box = function() fit_et_box(X, b, d, lo, up))
    for (nm in names(qfun)) local({
      q <- qfun[[nm]](d); k <- nm
      sol[[paste0("GREG.", k)]]   <<- function() fit_l2(X, b, d, q)
      sol[[paste0("NonNeg.", k)]] <<- function() huber_newton_q(X, b, d, q, 1e-3 * d, rep(Inf, n))
      sol[[paste0("Bounded.", k)]] <<- function() huber_newton_q(X, b, d, q, lo * d, up * d)
      if (do_survey) sol[[paste0("survey.", k)]] <<- function() fit_survey_cal(X, b, d, method = "linear", bounds = c(lo, up), q = q)
    })
    E <- W <- list()
    for (m in names(sol)) {
      w0 <- tryCatch(sol[[m]](), error = function(e) NULL, warning = function(w) NULL)
      it <- if (is.null(attr(w0, "iterations"))) NA else attr(w0, "iterations")
      w  <- as.numeric(w0)
      ok <- length(w) == n && all(is.finite(w)) && (m %in% c("HT", "Hajek") || cal_residual(X, b, w) < CAL_TOL)
      e  <- if (ok) colSums(w * Y) / N - tru else rep(NA_real_, 4)
      se <- rep(NA_real_, 4); sf <- se
      k  <- sub(".*\\.", "", m)
      if (ok && k %in% names(qfun) && grepl("^(GREG|Bounded)", m)) {   # Remark 7, all-unit and free-unit residuals
        q  <- qfun[[k]](d)
        be <- solve(crossprod(X, X / q), crossprod(X, Y / q))
        se <- sqrt(colSums((1 - 1 / d) * w^2 * (Y - X %*% be)^2)) / N
        if (grepl("^Bounded", m)) {
          fr <- w > lo * d * (1 + 1e-9) & w < up * d * (1 - 1e-9)
          bf <- tryCatch(solve(crossprod(X[fr, ], X[fr, ] / q[fr]), crossprod(X[fr, ], Y[fr, ] / q[fr])), error = function(e) NULL)
          if (!is.null(bf)) sf <- sqrt(colSums((1 - 1 / d) * w^2 * (Y - X %*% bf)^2)) / N
        }
      }
      E[[m]] <- data.frame(rep = r, method = m, outcome = colnames(Y4), ok = ok, err = e, se = se, se_free = sf)
      W[[m]] <- if (ok) data.frame(rep = r, method = m, ok = TRUE, iter = it, neg = mean(w < 0), min_g = min(w / d), max_g = max(w / d),
                          at_L = mean(w <= lo * d * (1 + 1e-6)), at_U = mean(w >= up * d * (1 - 1e-6)), ess = sum(w)^2 / sum(w^2) / n) else
                 data.frame(rep = r, method = m, ok = FALSE, iter = NA, neg = NA, min_g = NA, max_g = NA, at_L = NA, at_U = NA, ess = NA)
    }
    est[[r]] <- do.call(rbind, E); wts[[r]] <- do.call(rbind, W)
  }
  V <- outer(names(qfun), colnames(Y4), Vectorize(function(k, o) sqrt(VN(pi_pop, qfun[[k]](1 / pi_pop), Y4[, o]))))
  dimnames(V) <- list(names(qfun), colnames(Y4))
  list(gamma = gamma, est = cbind(gamma = gamma, do.call(rbind, est)), wts = cbind(gamma = gamma, do.call(rbind, wts)),
       V = V, pi_range = range(pi_pop), sc_range = range(sc))
}
out <- lapply(c(0, 0.5, 1), run)
saveRDS(list(seed = pop_seed, B = B, out = out), outfile)
