# Real-data example: U.S. counties, 1992 Census of Agriculture (Section 7).
#
# Data: agpop of the R package SDAResources (Lu and Lohr); copy in data/agpop.RData.
# Study variables: 1992 county totals.  Auxiliary variables: the 1987 values and region.
# The variance function is estimated from the previous census interval (1987 values regressed on
# 1982 values), so everything used for the design and for the weights is known before 1992.
# When the bounded problem is infeasible, the GREG weights are used, as in Section 3.3 of the paper.
#
# Usage: Rscript scripts/q1_agcensus.R [B = 5000]     runs the simulation (about 8 minutes on two cores)
#        Rscript scripts/q1_agcensus.R tables        rewrites the tables from results/q1/agcensus.rds
a <- commandArgs(trailingOnly = TRUE); tables_only <- length(a) >= 1 && a[1] == "tables"
B <- if (length(a) >= 1 && !tables_only) as.integer(a[1]) else 5000L
suppressPackageStartupMessages({library(survey); library(lpSolve)})
source("R/config.R"); MAX_ITER <- 1000
Q_CHOICE <- "one"; source("R/calibration_function_q.R")
cal_residual <- function(X, b, w) max(abs(as.vector(crossprod(X, w)) - b)) / (nrow(X) + max(abs(b)))
lo <- 0.5; up <- 2.5; n_exp <- 300; pi_floor <- 0.01; zz <- qnorm(.975)

## ---- population ------------------------------------------------------------------------------
e <- new.env(); load("data/agpop.RData", e)
ag <- as.data.frame(lapply(e$agpop, function(v) { attributes(v) <- NULL; v }))
ag <- ag[complete.cases(ag) & ag$acres82 > 0 & ag$acres87 > 0, ]; N <- nrow(ag)
yv <- c("acres92", "farms92", "largef92", "smallf92"); Y_pop <- as.matrix(ag[yv]); truth <- colMeans(Y_pop)
aux <- function(yr) { v <- as.matrix(ag[paste0(c("acres", "farms", "largef", "smallf"), yr)])
  cbind(1, scale(v), NC = ag$region == "NC", NE = ag$region == "NE", W = ag$region == "W") }
X_pop <- aux(87); b <- colSums(X_pop)

## ---- variance function: Var(y | x) proportional to size^(2 g), fitted by iterated weighted regression
fit_g <- function(y, X, size) { g <- 0
  for (k in 1:100) { w <- size^(-2 * g); r <- as.vector(y - X %*% solve(crossprod(X, w * X), crossprod(X, w * y)))
    g1 <- unname(coef(lm(log(r^2) ~ log(size)))[2]) / 2; if (abs(g1 - g) < 1e-6) break; g <- g1 }
  g1 }
g82 <- fit_g(ag$acres87, aux(82), ag$acres82); g87 <- fit_g(ag$acres92, X_pop, ag$acres87); g <- round(g82, 2)

## ---- designs: Poisson sampling with expected size 300 ------------------------------------------
pi_IF <- { s <- ag$acres87^g; f <- function(k) sum(pmin(1, pmax(pi_floor, k * s))) - n_exp
  k <- uniroot(f, c(0, 10 * n_exp / sum(s)), tol = 1e-14)$root; pmin(1, pmax(pi_floor, k * s)) }
# Model variance: size^(2 g) with the same floor and cap as the design, that is, q_i = pi_i^2 for the
# Isaki-Fuller design.  Without the floor the q_i differ by a factor of 5e9, because a few counties
# have almost no farmland, and the ridge of Algorithm 1 then makes the iteration very slow.
q_model <- pi_IF^2
designs <- list(EP = rep(n_exp / N, N), IF = pi_IF)
qfun <- list(one = function(d, S) rep(1, length(d)), chisq = function(d, S) 1 / d, inv2 = function(d, S) 1 / d^2,
             opt = function(d, S) 1 / pmax(d * (d - 1), 1e-8), model = function(d, S) q_model[S])
# equal probabilities: the distances that depend on d_i only all give constant q_i;
# Isaki-Fuller design: q_i = 1/d_i^2 is the model variance
dist_of <- list(EP = c("one", "model"), IF = c("one", "chisq", "inv2", "opt"))
VN <- function(pi, q, y) { w <- pi / q; be <- solve(crossprod(X_pop, w * X_pop), crossprod(X_pop, w * y))
  sum((1 - pi) / pi * (y - as.vector(X_pop %*% be))^2) / N^2 }

one_sample <- function(S, d, dist, keep_w = FALSE) {
  X <- X_pop[S, , drop = FALSE]; Y <- Y_pop[S, , drop = FALSE]; n <- length(d); out <- list(); W <- list()
  add <- function(m, w, q = NULL, inf = FALSE) {
    ok <- length(w) == n && all(is.finite(w)); er <- se <- rep(NA_real_, 4)
    if (ok) { er <- colSums(w * Y) / N - truth
      if (!is.null(q)) { be <- solve(crossprod(X, X / q), crossprod(X, Y / q)); se <- sqrt(colSums((1 - 1 / d) * w^2 * (Y - X %*% be)^2)) / N } }
    gi <- if (ok) w / d else NA
    out[[m]] <<- data.frame(method = m, y = yv, ok = ok, err = er, se = se, neg = sum(gi < 0), min_g = min(gi), max_g = max(gi),
                            clip = if (ok) sum(gi <= lo * (1 + 1e-6) | gi >= up * (1 - 1e-6)) else NA, infeasible = inf)
    if (keep_w) W[[m]] <<- w }
  tr <- function(f) tryCatch(as.numeric(f), error = function(e) NULL, warning = function(w) NULL)
  add("HT", d); add("Hajek", d * N / sum(d)); feas <- NA
  for (k in dist) { q <- qfun[[k]](d, S)
    wg <- tr(fit_l2(X, b, d, q)); wb <- tr(huber_newton_q(X, b, d, q, lo * d, up * d))
    if (is.null(wb) && is.na(feas)) feas <- check_feasibility(X, b, lo * d, up * d) != "infeasible"
    inf <- is.null(wb) && !feas
    add(paste0("GREG.", k), wg, q); add(paste0("Bounded.", k), if (inf) wg else wb, q, inf) }
  r <- do.call(rbind, out); if (keep_w) attr(r, "W") <- W; r }

if (tables_only) { z <- readRDS("results/q1/agcensus.rds"); B <- z$B; res <- z$res } else {
res <- parallel::mclapply(names(designs), mc.cores = if (.Platform$OS.type == "windows") 1L else 2L, FUN = function(D) { pi <- designs[[D]]
  sims <- lapply(1:B, function(r) { set.seed(7000 + r); S <- which(runif(N) < pi); cbind(rep = r, one_sample(S, 1 / pi[S], dist_of[[D]])) })
  V <- sapply(yv, function(v) sapply(dist_of[[D]], function(k) sqrt(VN(pi, qfun[[k]](1 / pi, 1:N), ag[[v]]))))
  list(design = D, sims = do.call(rbind, sims), V = V) }); names(res) <- names(designs)
saveRDS(list(B = B, N = N, g = g, g82 = g82, g87 = g87, truth = truth, designs = designs, res = res), "results/q1/agcensus.rds")
}

## ---- report ----------------------------------------------------------------------------------
options(width = 150); rms <- function(x) sqrt(mean(x^2))
cat(sprintf("N = %d; g from 1982-87: %.3f; g from 1987-92: %.3f; used %.2f\n", N, g82, g87, g))
cat(sprintf("IF design: pi range %.4f-%.4f, certainty units %d, at the floor %d; design weights up to %.0f\n", min(pi_IF), max(pi_IF), sum(pi_IF == 1), sum(pi_IF == pi_floor), 1 / min(pi_IF)))
for (D in names(res)) { s <- res[[D]]$sims; cat("\ninfeasible for the range:", length(unique(s$rep[s$infeasible])), "of", B); bad <- unique(s$rep[!s$ok]); cat("\n=====", D, " failures:", length(bad), "\n"); if (length(bad)) print(table(s$method[!s$ok]) / 4); s <- s[!(s$rep %in% bad), ]
  ord <- intersect(c("HT", "Hajek", paste0("GREG.", names(qfun)), paste0("Bounded.", names(qfun))), unique(s$method))
  R <- tapply(s$err, list(s$method, s$y), rms)[ord, yv]; cat("relative RMSE (%)\n"); print(round(100 * sweep(R, 2, truth, "/"), 2))
  M <- tapply(s$err, list(s$method, s$y), mean)[ord, yv]; cat("relative bias (%)\n"); print(round(100 * sweep(M, 2, truth, "/"), 2))
  cat("V_N^(1/2), relative (%)\n"); print(round(100 * sweep(res[[D]]$V, 2, truth, "/"), 2))
  z <- s[!is.na(s$se), ]; cv <- tapply(100 * (abs(z$err) <= zz * z$se), list(z$method, z$y), mean)[, yv]; sr <- tapply(z$se, list(z$method, z$y), rms)[, yv] / tapply(z$err, list(z$method, z$y), sd)[, yv]
  cat("coverage | SE/SD\n"); print(round(cbind(cv, sr), 2))
  w <- s[s$y == "acres92", ]; W <- sapply(split(w, w$method), function(u) c(neg_samples = 100 * mean(u$neg > 0), any_clip = 100 * mean(u$clip > 0), mean_clip = mean(u$clip), min_g = min(u$min_g), max95 = unname(quantile(u$max_g, .95)))); print(round(t(W)[ord, ], 2)) }

## ---- one sample in detail: the first sample from the Isaki-Fuller design -------------------------
set.seed(7001); S <- which(runif(N) < pi_IF); d <- 1 / pi_IF[S]; o <- one_sample(S, d, dist_of$IF, keep_w = TRUE)
cat("\nFirst sample: n =", length(S), "; by region:", paste(names(table(ag$region[S])), table(ag$region[S])), "; design weights", round(range(d), 1), "\n")
cat("census totals:", round(truth * N), "\n")
for (v in yv) { u <- o[o$y == v, ]; print(data.frame(y = v, method = u$method, total = round((u$err + truth[[v]]) * N), se = round(u$se * N), error_pct = round(100 * u$err / truth[[v]], 2),
  neg = u$neg, min_g = round(u$min_g, 2), max_g = round(u$max_g, 2), at_limit = u$clip, infeasible = u$infeasible), row.names = FALSE) }
cat("calibration variables: HT error in %:", round(100 * (colSums(d * X_pop[S, ]) - b) / N, 2), "\n")

## ---- LaTeX rows ------------------------------------------------------------------------------------
qlab <- c(one = "$q_i\\equiv1$", chisq = "$q_i=d_i^{-1}$", inv2 = "$q_i=d_i^{-2}$", opt = "optimal", model = "model variance")
row1 <- function(m, label, dist) { u <- o[o$method == m, ]; rownames(u) <- u$y; g <- function(v, k, dg) sprintf(paste0("%.", dg, "f (%.", dg, "f)"), (u[v, "err"] + truth[[v]]) * N / k, u[v, "se"] * N / k)
  out <- sum({ w <- attr(o, "W")[[m]] / d; w <= lo * (1 + 1e-6) | w >= up * (1 - 1e-6) })
  sprintf("%s & %s & $%.2f$ & %.2f & %d & %s & %s & %s & %s\\\\", label, dist, u$min_g[1], u$max_g[1], out, g("acres92", 1e6, 1), g("farms92", 1e3, 0), g("largef92", 1e3, 1), g("smallf92", 1e3, 1)) }
r <- c(); for (f in c("GREG", "Bounded")) { if (f == "Bounded") r <- c(r, "\\addlinespace"); for (k in c("one", "chisq", "inv2")) r <- c(r, row1(paste0(f, ".", k), if (k == "one") c(GREG = "GREG", Bounded = "Bounded $L_2$")[[f]] else "", qlab[[k]])) }
ht <- function(m, lab) { u <- o[o$method == m, ]; rownames(u) <- u$y; v <- (u$err + truth) * N; sprintf("%s & & & & & %.1f & %.0f & %.1f & %.1f\\\\", lab, v[1] / 1e6, v[2] / 1e3, v[3] / 1e3, v[4] / 1e3) }
tt <- truth * N
r <- c(ht("HT", "HT"), ht("Hajek", "H\\'ajek"), "\\addlinespace", r, "\\midrule", sprintf("Census total & & & & & %.1f & %.0f & %.1f & %.1f\\\\", tt[1] / 1e6, tt[2] / 1e3, tt[3] / 1e3, tt[4] / 1e3))
writeLines(r, "results/q1/agcensus_latex_sample.txt"); cat("\n", paste(r, collapse = "\n"), "\n")
row2 <- function(D, m, label, dist) { s <- res[[D]]$sims; s <- s[!(s$rep %in% unique(s$rep[!s$ok])), ]; u <- s[s$method == m, ]
  R <- sapply(yv, function(v) 100 * rms(u$err[u$y == v]) / truth[[v]]); C <- sapply(yv, function(v) 100 * mean(abs(u$err[u$y == v]) <= zz * u$se[u$y == v])); w <- u[u$y == yv[1], ]
  ex <- if (is.na(C[1])) c("--", "--", "--", "--") else c(sprintf("%.0f", C[1]), sprintf("%.0f", C[4]), if (grepl("GREG", m)) sprintf("%.0f", 100 * mean(w$neg > 0)) else "--", sprintf("%.1f", mean(w$clip)))
  paste0(label, " & ", dist, " & ", paste(sprintf("%.2f", R), collapse = " & "), " & ", paste(ex, collapse = " & "), "\\\\") }
r <- c("\\multicolumn{10}{l}{\\emph{Equal probabilities}}\\\\", row2("EP", "HT", "HT", ""), row2("EP", "GREG.one", "GREG", "constant $q_i$"), row2("EP", "GREG.model", "", "model variance"),
  row2("EP", "Bounded.one", "Bounded $L_2$", "constant $q_i$"), row2("EP", "Bounded.model", "", "model variance"), "\\midrule", "\\multicolumn{10}{l}{\\emph{Isaki--Fuller design for the acreage}}\\\\", row2("IF", "HT", "HT", ""))
for (f in c("GREG", "Bounded")) for (k in c("one", "chisq", "inv2", "opt")) r <- c(r, row2("IF", paste0(f, ".", k), if (k == "one") c(GREG = "GREG", Bounded = "Bounded $L_2$")[[f]] else "", qlab[[k]]))
writeLines(r, "results/q1/agcensus_latex_sim.txt"); cat("\n", paste(r, collapse = "\n"), "\n")

## ---- statements quoted in the text -------------------------------------------------------------------
s <- res$IF$sims; inf <- unique(s$rep[s$infeasible]); bad <- unique(s$rep[!s$ok])
ne <- sapply(inf, function(r) { set.seed(7000 + r); S <- which(runif(N) < pi_IF); u <- ag$region[S] == "NE"; c(sum(u), up * sum(1 / pi_IF[S][u])) })
cat("\nIF design: expected n by region:", paste(names(table(ag$region)), round(tapply(pi_IF, ag$region, sum), 1)), "; counties:", table(ag$region), "\n")
cat("infeasible:", length(inf), "; of these, Northeast count out of reach even at the upper limit:", sum(ne[2, ] < sum(ag$region == "NE")), "\n")
for (r in bad) { set.seed(7000 + r); S <- which(runif(N) < pi_IF); cat("sample", r, "left out; region counts:", paste(names(table(ag$region[S])), table(ag$region[S])), "\n") }
A <- function(m) { e <- s[!(s$rep %in% bad) & s$method == m & s$y == "acres92", "err"]; rms(e) }; cat("acreage RMSE ratios: GREG q=1 / d^-2", A("GREG.one") / A("GREG.inv2"), "; bounded/GREG q=1", A("Bounded.one") / A("GREG.one"), "; bounded/GREG d^-2", A("Bounded.inv2") / A("GREG.inv2"), "; GREG d^-2 / optimal", A("GREG.inv2") / A("GREG.opt"), "\n")
