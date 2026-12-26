# Tables S1 and S2, part 2 of 3.
# Re-time the first 50 samples per gamma after a warm-up, and put the new times
# into the saved results. Estimates, weights and success rates are not changed.
# Run from the main folder, after scripts/timing_1_run.R.
source("R/packages.R"); source("R/config.R")
source("R/generate_population.R"); source("R/calibration_function_q.R")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1)

file <- "results_timing/all_results.rds"
results <- readRDS(file)
# one sample (number r, same seed as in the main simulation) for one gamma
one <- function(g, r) {
  z <- suppressWarnings(run_design(g, n = main_n, lo = main_lo, up = main_up, B = 1,
                                   seed0 = 5000 + r - 1, time_R = 1,
                                   time_reps = main_time_reps))
  z$rep <- r
  z
}
if (!exists("warmup_min")) warmup_min <- 3
message("Warm-up for ", warmup_min, " minutes (not used) ...")
t0 <- Sys.time(); r <- 0
while (difftime(Sys.time(), t0, units = "mins") < warmup_min) {
  r <- r %% main_time_R + 1
  for (g in gammas) one(g, r)
}

# Take the gammas in turn (sample 1 for each gamma, then sample 2, ...), so that a slow
# period of the computer affects all three columns and not only the first one.
new <- lapply(gammas, function(g) vector("list", main_time_R))
for (r in seq_len(main_time_R)) {
  for (j in (seq_along(gammas) + r - 2) %% length(gammas) + 1) new[[j]][[r]] <- one(gammas[j], r)
  if (r %% 10 == 0) message("  timed ", r, " of ", main_time_R, " samples")
}
new <- lapply(new, function(z) do.call(rbind, z))
names(new) <- paste0("gamma=", gammas)

for (nm in names(results)) {
  old <- results[[nm]]; z <- new[[nm]]
  i <- match(paste(old$rep, old$method), paste(z$rep, z$method))
  k <- !is.na(i)
  # same samples and same weights as before?
  stopifnot(sum(k) == nrow(z), identical(old$ok[k], z$ok[i[k]]),
            isTRUE(all.equal(old$essn[k], z$essn[i[k]], tolerance = 1e-6)))
  old$med_ms[k] <- z$med_ms[i[k]]; old$iqr_ms[k] <- z$iqr_ms[i[k]]
  results[[nm]] <- old
}
backup <- "results_timing/all_results_before_retiming.rds"
if (!file.exists(backup)) invisible(file.copy(file, backup))
saveRDS(results, file)

# The setup steps do the same work for every gamma, so each row should be nearly constant.
cat("\nMedian setup time in ms (should be similar across gamma):\n")
print(round(sapply(results, function(r) {
  s <- r[grepl("_setup", r$method), ]; tapply(s$med_ms, s$method, median, na.rm = TRUE)
}), 2))
cat("\nsvydesign setup time in ms, by block of 10 samples (should be stable down each column):\n")
print(round(sapply(new, function(r) {
  s <- r[r$method == "Linear_setup", ]
  tapply(s$med_ms, ceiling(s$rep / 10), median, na.rm = TRUE)
}), 2))
cat("\nOSQP failures: "); print(sapply(results, function(r) sum(!r$ok[r$method == "OSQP"])))
message("Re-timing finished. Now run scripts/timing_3_tables.R")
