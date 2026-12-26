# Five populations: RMSE, V_N and coverage of the three distances (nonlinear and linear outcomes).
rms <- function(x) sqrt(mean(x^2)); zz <- qnorm(.975); options(width = 170)
R <- NULL
for (s in 1:5) { z <- readRDS(sprintf("results/q1/qchoice_pop%d.rds", s))
  for (o in z$out) { e <- o$est; bad <- unique(e$rep[!e$ok & !grepl("survey", e$method)]); e <- e[!(e$rep %in% bad) & !grepl("survey", e$method), ]
    r <- tapply(e$err, list(e$method, e$outcome), rms); sdv <- tapply(e$err, list(e$method, e$outcome), sd)
    cv <- tapply(100 * (abs(e$err) <= zz * e$se), list(e$method, e$outcome), mean)
    w <- o$wts[!(o$wts$rep %in% bad), ]; ng <- tapply(100 * (w$neg > 0), w$method, mean)
    for (y in c("lin_hom", "nonlin_hom", "lin_IF", "nonlin_IF")) R <- rbind(R, data.frame(seed = s, gamma = o$gamma, outcome = y, dropped = length(bad),
      HT = r["HT", y], Haj = r["Hajek", y], BET = r["ET_box", y], G1 = r["GREG.one", y], Gd = r["GREG.chisq", y], Gd2 = r["GREG.inv2", y], Go = r["GREG.opt", y],
      B1 = r["Bounded.one", y], Bd = r["Bounded.chisq", y], Bd2 = r["Bounded.inv2", y], Bo = r["Bounded.opt", y], sdG2 = sdv["GREG.inv2", y], V2 = o$V["inv2", y], Vopt = o$V["opt", y],
      cG1 = cv["GREG.one", y], cB1 = cv["Bounded.one", y], cGd2 = cv["GREG.inv2", y], cBd2 = cv["Bounded.inv2", y], negG1 = ng["GREG.one"], negGd2 = ng["GREG.inv2"])) } }
R <- R[!(R$gamma == 0 & grepl("IF", R$outcome)), ]
pr <- R; num <- sapply(pr, is.numeric); pr[num] <- lapply(pr[num], round, 4); pr[c("cG1","cB1","cGd2","cBd2","negG1","negGd2")] <- lapply(R[c("cG1","cB1","cGd2","cBd2","negG1","negGd2")], round, 1)
print(pr[order(pr$outcome, pr$gamma, pr$seed), ], row.names = FALSE)
R$g2_g1 <- R$Gd2 / R$G1; R$b2_g2 <- R$Bd2 / R$Gd2; R$b1_g1 <- R$B1 / R$G1; R$bd_gd <- R$Bd / R$Gd; R$bet_b2 <- R$BET / R$Bd2; R$g2_go <- R$Gd2 / R$Go; R$bo_go <- R$Bo / R$Go; R$ht_b1 <- R$HT / R$B1; R$haj_b1 <- R$Haj / R$B1; R$sd_v <- R$sdG2 / R$V2
cat("\nranges over the five populations\n")
print(aggregate(cbind(g2_g1, g2_go, bo_go, b2_g2, b1_g1, bd_gd, bet_b2, haj_b1, sd_v, cGd2, cBd2) ~ outcome + gamma, R, function(v) paste(round(range(v), 2), collapse = " to ")), row.names = FALSE)
