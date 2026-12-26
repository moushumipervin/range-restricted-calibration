# Project configuration


gammas <- c(0, 0.5, 1)
CAL_TOL    <- 1e-8             # relative calibration tolerance
MAX_ITER   <- 1000              # 100 is too small for one IRLS call at gamma = 0
BOUND_TOL  <- 1e-10            # tolerance for checking L*d <= w <= U*d

if (is.null(gammas) || length(gammas) == 0L) {
  stop("Set gammas in R/config.R to the exact values used in the study.")
}

# Main simulation settings from the supplied driver
main_n <- 500
main_lo <- 0.5
main_up <- 2.5
main_B <- 1000
main_time_R <- 50
main_time_reps <- 20

# Distance weights q_i: "one" = q_i = 1 (paper); "chisq" = q_i = 1/d_i (chi-square distance)
Q_CHOICE <- "one"
make_q <- function(d, choice = Q_CHOICE) switch(choice, one = rep(1, length(d)), chisq = 1/d, stop("bad Q_CHOICE"))
