# LaTeX rows for the tables on the choice of q_i and the Isaki-Fuller design.
# Input: results/q1/qchoice_pop1.rds.  Output: results/q1/qchoice_latex_*.txt
z <- readRDS("results/q1/qchoice_pop1.rds"); zz <- qnorm(.975)
rms <- function(x) sqrt(mean(x^2)); O <- setNames(z$out, c("0", "0.5", "1"))
est <- lapply(O, function(o) { e <- o$est; stopifnot(all(e$ok[!grepl("survey", e$method)])); e[!grepl("survey", e$method), ] })
oc <- c("lin_hom", "nonlin_hom", "lin_IF", "nonlin_IF")
cols <- list(c("0","lin_hom"), c("0","nonlin_hom"), c("0.5","lin_hom"), c("0.5","nonlin_hom"), c("0.5","lin_IF"), c("0.5","nonlin_IF"),
             c("1","lin_hom"), c("1","nonlin_hom"), c("1","lin_IF"), c("1","nonlin_IF"))
get <- function(m, cl) { e <- est[[cl[1]]]; e[e$method == m & e$outcome == cl[2], ] }
qs <- c(one = "$q_i\\equiv1$", chisq = "$q_i=d_i^{-1}$", inv2 = "$q_i=d_i^{-2}$", opt = "optimal")
base <- c(HT = "HT", Hajek = "H\\'ajek", ET = "ET", EL = "EL", ET_box = "Bounded ET")
fam <- c(GREG = "GREG", NonNeg = "Non-negative $L_2$", Bounded = "Bounded $L_2$")
fam_main <- fam[c("GREG", "Bounded")]          # the non-negative method is in the supporting information
lab <- function(f, k) paste0(if (k == "one") fam[[f]] else "", " & ", qs[[k]])
is_model <- function(k, cl) (k == "one" && grepl("hom", cl[2])) || (k == "inv2" && grepl("IF", cl[2]))
w <- function(x, f) writeLines(x, file.path("results/q1", paste0("qchoice_latex_", f, ".txt")))
## Table: 100 x RMSE
r <- c(sapply(names(base), function(m) paste0(base[[m]], " & & ", paste(sapply(cols, function(cl) sprintf("%.2f", 100 * rms(get(m, cl)$err))), collapse = " & "), "\\\\")))
for (f in names(fam_main)) { r <- c(r, "\\addlinespace"); for (k in names(qs)) r <- c(r, paste0(lab(f, k), " & ", paste(sapply(cols, function(cl) {
  v <- sprintf("%.2f", 100 * rms(get(paste0(f, ".", k), cl)$err)); if (is_model(k, cl)) paste0("\\textbf{", v, "}") else v }), collapse = " & "), "\\\\")) }
w(r, "rmse")
## the same for the non-negative method (supporting information, quoted in the text)
r <- NULL; for (k in names(qs)) r <- c(r, paste0(lab("NonNeg", k), " & ", paste(sapply(cols, function(cl) sprintf("%.2f", 100 * rms(get(paste0("NonNeg.", k), cl)$err))), collapse = " & "), "\\\\"))
w(r, "rmse_nonneg")
## Table: intervals, nonlinear outcomes
nl <- cols[c(2, 4, 6, 8, 10)]; r <- NULL
for (f in c("GREG", "Bounded")) { if (f == "Bounded") r <- c(r, "\\addlinespace"); for (k in names(qs)) r <- c(r, paste0(lab(f, k), " & ", paste(sapply(nl, function(cl) { e <- get(paste0(f, ".", k), cl)
  sprintf("%.2f & %.1f", rms(e$se) / sd(e$err), 100 * mean(abs(e$err) <= zz * e$se)) }), collapse = " & "), "\\\\")) }
w(r, "coverage")
## Table: 100 x bias and SD, nonlinear outcomes
f1 <- function(m, cl) { e <- get(m, cl); sprintf("$%.2f$ & %.2f", 100 * mean(e$err), 100 * sd(e$err)) }
r <- sapply(names(base), function(m) paste0(base[[m]], " & & ", paste(sapply(nl, function(cl) f1(m, cl)), collapse = " & "), "\\\\"))
for (f in names(fam)) { r <- c(r, "\\addlinespace"); for (k in names(qs)) r <- c(r, paste0(lab(f, k), " & ", paste(sapply(nl, function(cl) f1(paste0(f, ".", k), cl)), collapse = " & "), "\\\\")) }
w(r, "bias")
## Table: paired RMSE ratios with bootstrap intervals
set.seed(2024); IDX <- replicate(5000, sample.int(1000, replace = TRUE))
ratio <- function(a, b, cl) { x <- get(a, cl); y <- get(b, cl); stopifnot(identical(x$rep, y$rep)); a2 <- x$err^2; b2 <- y$err^2
  bs <- sqrt(colMeans(matrix(a2[IDX], 1000)) / colMeans(matrix(b2[IDX], 1000))); c(sqrt(mean(a2) / mean(b2)), quantile(bs, c(.025, .975))) }
pairs <- list(c("Bounded.one","GREG.one","Bounded $L_2$ / GREG, $q_i\\equiv1$"), c("Bounded.chisq","GREG.chisq","Bounded $L_2$ / GREG, $q_i=d_i^{-1}$"),
              c("Bounded.inv2","GREG.inv2","Bounded $L_2$ / GREG, $q_i=d_i^{-2}$"), c("Bounded.opt","GREG.opt","Bounded $L_2$ / GREG, optimal"),
              c("GREG.inv2","GREG.opt","GREG, $q_i=d_i^{-2}$ / GREG, optimal"), c("Bounded.one","Hajek","Bounded $L_2$, $q_i\\equiv1$ / H\\'ajek"),
              c("Bounded.chisq","ET_box","Bounded $L_2$, $q_i=d_i^{-1}$ / bounded ET"), c("Bounded.inv2","ET_box","Bounded $L_2$, $q_i=d_i^{-2}$ / bounded ET"))
r <- unlist(lapply(pairs, function(p) { v <- sapply(nl, function(cl) ratio(p[1], p[2], cl))
  c(paste0(p[3], " & ", paste(sprintf("%.3f", v[1, ]), collapse = " & "), "\\\\"), paste0(" & ", paste(sprintf("{\\scriptsize[%.3f, %.3f]}", v[2, ], v[3, ]), collapse = " & "), "\\\\")) }))
w(r, "ratio")
## Table: weights (they do not depend on the outcome)
r <- NULL
for (g in names(O)) { wt <- O[[g]]$wts; first <- TRUE
  ms <- if (g == "0") c("GREG.one","ET","EL","ET_box","NonNeg.one","Bounded.one") else c(paste0("GREG.", names(qs)), "ET", "EL", "ET_box", paste0("NonNeg.", names(qs)), paste0("Bounded.", names(qs)))
  if (g != "0") r <- c(r, "\\midrule")
  for (m in ms) { u <- wt[wt$method == m, ]; k <- sub(".*\\.", "", m); f <- sub("\\..*", "", m)
    l <- if (m %in% names(base)) paste0(base[[m]], " & ") else if (g == "0") paste0(fam[[f]], " & any") else lab(f, k)
    r <- c(r, paste0(if (first) g else "", " & ", l, sprintf(" & %.3f & %.2f & $%.2f$ & %.0f & %.0f & %.2f & %.2f & %.2f\\\\", mean(u$ess), quantile(u$max_g, .95), min(u$min_g), 100 * mean(u$neg > 0),
        100 * mean(u$at_L + u$at_U > 0), 100 * mean(u$at_L), 100 * mean(u$at_U), 100 * max(u$at_L)))); first <- FALSE } }
w(r, "weights")
