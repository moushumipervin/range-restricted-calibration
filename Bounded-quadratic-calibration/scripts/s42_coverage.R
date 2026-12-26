# Section S4.2: coverage of the GREG intervals for Y2 at gamma = 0, by the number of the ten
# units with the largest z4 that are in the sample.
# Uses results/q1/qchoice_pop1.rds and results/q1/sens_pop1.rds.
e <- readRDS("results/q1/qchoice_pop1.rds")$out[[1]]$est
e <- e[e$method == "GREG.one" & e$outcome == "nonlin_hom", ]
s <- readRDS("results/q1/sens_pop1.rds")$res
s <- s[s$gamma == 0 & s$method == "GREG", ]
m <- merge(e[c("rep", "err", "se")], s[c("rep", "ntop", "Nonlinear")], by = "rep")
stopifnot(nrow(m) == 1000, max(abs(m$err - m$Nonlinear)) < 1e-6)   # the same samples
cover <- abs(m$err) <= qnorm(.975) * m$se
cat(sprintf("None of the ten units in the sample: %d samples, coverage %.0f%%\n", sum(m$ntop == 0), 100 * mean(cover[m$ntop == 0])))
cat(sprintf("Two or more in the sample:           %d samples, coverage %.0f%%\n", sum(m$ntop >= 2), 100 * mean(cover[m$ntop >= 2])))
