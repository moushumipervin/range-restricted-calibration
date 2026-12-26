# Design-based (Poisson) asymptotic variance of the GREG estimator for different q_i:
# beta_N = argmin sum_U (pi_i/q_i) (y_i - x_i'beta)^2,  V_N = N^-2 sum_U (d_i - 1) e_i^2.
repo <- "."   # run from the repository root
source(file.path(repo, "R/config.R")); source(file.path(repo, "R/generate_population.R"))
make_pi <- function(gamma, n) { f <- function(a) plogis(a + gamma*eta0); plogis(uniroot(function(a) sum(f(a)) - n, c(-30, 30))$root + gamma*eta0) }
out <- NULL
for (g in c(0, 0.5, 1)) {
  pi <- make_pi(g, 500); d <- 1/pi
  for (qn in c("one", "chisq", "opt")) {
    q <- switch(qn, one = rep(1, N), chisq = 1/d, opt = 1/(d*(d-1)))
    wt <- pi/q
    for (y in 1:2) {
      beta <- solve(crossprod(X_pop, wt*X_pop), crossprod(X_pop, wt*Y_pop[, y]))
      e <- Y_pop[, y] - as.vector(X_pop %*% beta)
      out <- rbind(out, data.frame(gamma = g, q = qn, y = ynames[y], asd = sqrt(sum((d-1)*e^2))/N, mean_e = mean(e)))
    }
  }
  cat(sprintf("gamma=%s: d range %.2f - %.2f, CV(d) %.2f; HT asd: %s\n", g, min(d), max(d), sd(d)/mean(d),
              paste(sprintf("%.4f", sqrt(colSums((d-1)*Y_pop^2))/N), collapse = " ")))
}
print(reshape(out[, c("gamma", "q", "y", "asd")], idvar = c("gamma", "q"), timevar = "y", direction = "wide"), digits = 4, row.names = FALSE)
