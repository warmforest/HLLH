# Motivating example of Section 1 (Table 1) and Supplementary Section S1 (Table S1).
# Four independent components with very different noise levels, serial dependence and transient
# changes in the mean:
#   n = 400; sd = (1, 1, 10, 10); errors: Gaussian AR(1), coefficient 0.3, unit-variance
#   stationary process scaled by sd (burn-in 100 observations, generated column by column)
#   61: components 1, 2 shift by +4 sd;   131: components 1, 2 return (-4 sd)
#   211: components 3, 4 shift by +4 sd;  321: components 3, 4 return (-4 sd)
#   (change points are the first index of the new segment)
# results/motivating_example/reference/ holds the results reported in the paper;
# verify/verify_toy.R checks that this script reproduces them exactly.
# Part 1: one realization (set.seed(2026); set.seed(2027) before each method): every method on the
#         4-dimensional series; HLLH component-level estimates and ECP on each component (Table 1).
# Part 2: N = 200 realizations, seeds 200000 + r (same data for every method): detection rate of each
#         change point (tolerance floor(alpha_n/2)), mean K-hat, proportion with K-hat = K and
#         spurious estimates per realization (Table S1). Per-realization estimates are also written.
source("R/methods.R"); source("R/metrics.R"); source("R/designs_list.R")   # alpha_n()
offsets <- read.csv("results_R/offsets.csv", stringsAsFactors = FALSE)
N0 <- 400; SD <- c(1, 1, 10, 10); CPS <- c(61, 131, 211, 321)
PHI <- 0.3; JUMP <- 4; BURN <- 100; SEED_TABLE <- 2026L; SEED_METHOD <- 2027L; SEED_BASE <- 200000L

toy_noise <- function() {
  m <- N0 + BURN; E <- matrix(0, m, 4); s <- sqrt(1 - PHI^2)
  for (l in 1:4) {
    z <- rnorm(m); e <- numeric(m); e[1] <- z[1]
    for (t in 2:m) e[t] <- PHI * e[t - 1] + s * z[t]
    E[, l] <- e
  }
  E[(BURN + 1):m, ] * rep(SD, each = N0)
}
toy_data <- function() {
  X <- toy_noise()
  add <- function(X, z, comp, d) { for (l in comp) X[z:N0, l] <- X[z:N0, l] + JUMP * SD[l] * d; X }
  X <- add(X, 61, 1:2, 1); X <- add(X, 131, 1:2, -1); X <- add(X, 211, 3:4, 1); X <- add(X, 321, 3:4, -1)
  X
}
METH <- c("HLLH", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP")
run <- function(meth, X) sort(round(to_paper_convention(get_method(meth)(X), meth, offsets)))
dir.create("results_R", showWarnings = FALSE)
get_inspect_threshold(N0, 4)   # cached with its own seed; does not change the RNG state

# ---- Part 1
set.seed(SEED_TABLE); X <- toy_data()
tab <- data.frame(series = c("4-dimensional", paste("Component", 1:4)))
for (meth in METH) {
  set.seed(SEED_METHOD)
  col <- c(paste(run(meth, X), collapse = ", "), rep("", 4))
  if (meth == "HLLH") {
    hh <- hllh(X, debug = TRUE)
    col[2:5] <- vapply(hh$comp, function(e) paste(e + 1, collapse = ", "), "")
  }
  if (meth == "ECP") col[2:5] <- vapply(1:4, function(l) paste(run("ECP", X[, l, drop = FALSE]), collapse = ", "), "")
  tab[[meth]] <- col
}
print(tab, right = FALSE)
write.csv(tab, "results_R/toy_example.csv", row.names = FALSE)
write.csv(X, "results_R/toy_example_data.csv", row.names = FALSE)

# ---- Part 2
reps <- as.integer(Sys.getenv("TOY_REPS", "200")); cores <- as.integer(Sys.getenv("K", "2"))
tol <- floor(alpha_n(N0) / 2)
rows <- list(); raw <- list()
for (meth in METH) {
  est <- parallel::mclapply(seq_len(reps), function(r) {
    set.seed(SEED_BASE + r); Xr <- toy_data()               # same data for every method
    tryCatch(run(meth, Xr), error = function(e) NA)
  }, mc.cores = cores)
  failed <- vapply(est, function(e) length(e) == 1 && is.na(e), TRUE)
  res <- lapply(seq_len(reps), function(r) evaluate_one(N0, CPS, if (failed[r]) numeric(0) else est[[r]], tol))
  det <- t(vapply(res, function(e) e$det, logical(4)))
  rows[[meth]] <- data.frame(method = meth, reps = reps, failures = sum(failed),
                             det_z1 = mean(det[, 1]), det_z2 = mean(det[, 2]),
                             det_z3 = mean(det[, 3]), det_z4 = mean(det[, 4]),
                             mean_Khat = mean(vapply(res, function(e) e$Khat, 0)),
                             P_exact = mean(vapply(res, function(e) e$Khat == 4, TRUE)),
                             spurious_per_rep = mean(vapply(res, function(e) e$spurious, 0)))
  raw[[meth]] <- data.frame(method = meth, rep = seq_len(reps),
                            est = vapply(est, function(e) paste(e, collapse = " "), ""))
  print(rows[[meth]])
}
write.csv(do.call(rbind, rows), "results_R/toy_example_reps.csv", row.names = FALSE)
write.csv(do.call(rbind, raw), "results_R/toy_example_estimates.csv", row.names = FALSE)
