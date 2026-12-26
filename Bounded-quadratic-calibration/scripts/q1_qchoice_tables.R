# Tables from q1_run_qchoice.R.  Usage: Rscript scripts/q1_qchoice_tables.R <rds>
a <- commandArgs(trailingOnly = TRUE); z <- readRDS(a[1]); options(width = 170)
rms <- function(x) sqrt(mean(x^2)); zz <- qnorm(.975)
ord <- c("HT","Hajek","ET","EL","ET_box", paste0(rep(c("GREG.","NonNeg.","Bounded."), each = 4), c("one","chisq","inv2","opt")))
main <- ord
for (o in z$out) {
  g <- o$gamma; e <- o$est; w <- o$wts
  okrep <- Reduce(intersect, lapply(main, function(m) unique(e$rep[e$method == m & e$ok])))
  cat(sprintf("\n######## seed %d gamma %s: matched samples %d | pi range %.4f-%.4f | error sd multiplier range %.3f-%.2f\n", z$seed, g, length(okrep), o$pi_range[1], o$pi_range[2], o$sc_range[1], o$sc_range[2]))
  fail <- tapply(!w$ok, w$method, sum); cat("failures:", paste(names(fail)[fail > 0], fail[fail > 0], sep = "=", collapse = ", "), "\n")
  e <- e[e$rep %in% okrep, ]; e <- e[e$method %in% main, ]
  f <- function(fun) { t <- tapply(e$err, list(e$method, e$outcome), fun); t[ord, c("lin_hom","nonlin_hom","lin_IF","nonlin_IF")] }
  R <- f(rms); cat("RMSE\n"); print(round(R, 4)); cat("bias / sd\n"); print(round(cbind(f(mean), f(sd)), 4))
  cat("V_N^(1/2); last row: minimum over the coefficient\n"); print(round(o$V, 4))
  s <- e[grepl("^(GREG|Bounded)", e$method), ]
  cv <- function(v) { t <- tapply(100 * (abs(s$err) <= zz * s[[v]]), list(s$method, s$outcome), mean, na.rm = TRUE); t[, c("lin_hom","nonlin_hom","lin_IF","nonlin_IF")] }
  ms <- tapply(s$se, list(s$method, s$outcome), rms)[, c("lin_hom","nonlin_hom","lin_IF","nonlin_IF")]
  cat("coverage of nominal 95% intervals | rms SE\n"); print(round(cbind(cv("se"), ms), 3))
  cat("coverage, free-unit residuals\n"); print(round(cv("se_free")[grepl("Bounded", rownames(cv("se_free"))), ], 1))
  w <- w[w$rep %in% okrep & w$method %in% ord, ]
  W <- sapply(split(w, w$method), function(u) c(pct_samples_neg = 100 * mean(u$neg > 0), any_bound = 100 * mean(u$at_L + u$at_U > 0), at_L = 100 * mean(u$at_L), at_U = 100 * mean(u$at_U), max_g95 = unname(quantile(u$max_g, .95)), min_g = min(u$min_g), ess = mean(u$ess), maxit = suppressWarnings(max(u$iter, na.rm = TRUE))))
  cat("weights\n"); print(round(t(W)[ord, ], 3))
}
