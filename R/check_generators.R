# Check that the R generators reproduce the Python ones.  For a few designs, compute
# over many replicates the mean and variance of every component in every segment and write
# them to results_R/gen_check_R.csv; python/check_generators.py writes the same statistics for
# the Python generators to results_R/gen_check_py.csv; compare_generators.R compares the two.
source("R/gen_designs.R"); source("R/designs_list.R")
set.seed(123)
cases <- list(
  list(group = "original", study = "S1", dep = "iid", case = "-", n = 250, p = 30),
  list(group = "original", study = "S2", dep = "ar1", case = "dense", n = 250, p = 30),
  list(group = "original", study = "S2", dep = "ma1", case = "sparse", n = 500, p = 30),
  list(group = "original", study = "S3", dep = "iid", case = "dense", n = 500, p = 30),
  list(group = "calibrated", study = "S1", dep = "iid", case = "x2", n = 250, p = 30),
  list(group = "calibrated", study = "S1dep", dep = "ar1", case = "x2", n = 250, p = 30),
  list(group = "null", study = "null", dep = "ma1", case = "-", n = 250, p = 30),
  list(group = "new", study = "E2", dep = "t3", case = "s5m2", n = 250, p = 30, s = 5, m = 2),
  list(group = "new", study = "E3", dep = "G-ar", case = "s5m2", n = 250, p = 30, s = 5, m = 2),
  list(group = "new", study = "E4", dep = "factor3", case = "s5m2", n = 250, p = 30, s = 5, m = 2),
  list(group = "new", study = "E6", dep = "mixed-ar", case = "s5m2", n = 500, p = 30, s = 5, m = 2),
  list(group = "new", study = "E5", dep = "bump-arG", case = "s5m2", n = 700, p = 30, s = 5, m = 2))
B <- as.integer(Sys.getenv("GEN_B", "2000"))
rows <- list()
for (st in cases) {
  S1 <- 0; S2 <- 0
  for (b in 1:B) { X <- gen_any(st)$X; S1 <- S1 + X; S2 <- S2 + X^2 }
  M <- S1 / B; V <- S2 / B - M^2
  bounds <- if (st$n == 700) c(1, seq(101, 601, 100), 701) else c(1, cps_for(st$n), st$n + 1)
  for (k in seq_len(length(bounds) - 1)) {
    idx <- bounds[k]:(bounds[k + 1] - 1)
    rows[[length(rows) + 1]] <- data.frame(design = paste(st$study, st$dep, st$case, st$n), segment = k,
      component = seq_len(st$p), mean = colMeans(M[idx, , drop = FALSE]), var = colMeans(V[idx, , drop = FALSE]))
  }
}
dir.create("results_R", showWarnings = FALSE)
write.csv(do.call(rbind, rows), "results_R/gen_check_R.csv", row.names = FALSE)
cat("written results_R/gen_check_R.csv\n")
