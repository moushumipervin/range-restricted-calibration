# How often does the Huber Newton line search accept the full step? (q_i = 1, all 3,000 samples)
repo <- "."   # run from the repository root
source(file.path(repo, "R/config.R")); MAX_ITER <- 1000; source(file.path(repo, "R/generate_population.R"))
Q_CHOICE <- "one"; source("R/calibration_function_q.R")
src <- deparse(huber_newton_q); i <- grep("lambda <- cand", src); stopifnot(length(i) == 1)
src[i] <- "STEPS <<- c(STEPS, step); lambda <- cand"; hn <- eval(parse(text = src))
for (qc in c("one", "chisq")) for (g in c(0, 0.5, 1)) {
  pi_pop <- make_pi(g, 500); STEPS <- numeric(0); nit <- integer(0)
  for (r in 1:1000) {
    set.seed(5000 + r); S <- which(rbinom(N, 1, pi_pop) == 1); X <- X_pop[S, , drop = FALSE]; d <- 1 / pi_pop[S]
    w <- hn(X, b, d, make_q(d, qc), 0.5 * d, 2.5 * d); nit <- c(nit, attr(w, "iterations"))
  }
  cat(sprintf("q=%s gamma=%s: %d Newton steps in 1000 samples, full step accepted in %.1f%%, smallest step %.4f; iterations median %g max %d\n",
              qc, g, length(STEPS), 100 * mean(STEPS == 1), min(c(STEPS, 1)), median(nit), max(nit)))
}
