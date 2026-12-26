# Figure 1: twenty-unit example. GREG weights, refitted linear weights and bounded weights.
# Run from the main folder:  Rscript scripts/figure1.R
suppressPackageStartupMessages(library(survey))
source("R/config.R"); source("R/calibration_function_q.R")
cal_residual <- function(X, b, w) max(abs(as.vector(crossprod(X, w)) - b)) / (nrow(X) + max(abs(b)))

i <- 1:20; xs <- exp((2 * i - 1) / 20); X <- cbind(1, xs)
d <- q <- rep(1, 20); Tx <- c(20, sum(xs) + 18); lo <- 0.5; up <- 2
w_greg <- fit_l2(X, Tx, d, q)
w_bd   <- as.numeric(huber_newton_q(X, Tx, d, q, lo * d, up * d, tol = 1e-12))
free   <- w_bd > lo + 1e-9 & w_bd < up - 1e-9
lambda <- qr.solve(X[free, ], (w_bd - d)[free])      # multiplier of the bounded solution
w_lin  <- d + as.vector(X %*% lambda)                # refitted linear weights, before clipping

pdf("results/tables/Figure_1.pdf", width = 6, height = 4)
par(mar = c(4, 4, 1, 1))
plot(xs, w_greg, type = "n", ylim = range(w_greg, w_lin, w_bd), xlab = expression(x[i]^"*"), ylab = "weight")
usr <- par("usr"); rect(usr[1], lo, usr[2], up, col = "grey92", border = NA); box()
points(xs, w_greg, pch = 1); points(xs, w_lin, pch = 4); points(xs, w_bd, pch = 0)
legend("topleft", c("GREG weight", "refitted linear weight", "bounded weight"), pch = c(1, 4, 0), bty = "n")
invisible(dev.off())
