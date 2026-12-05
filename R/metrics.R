# Evaluation measures (line-by-line translation of rand_index(), evaluate() and summarize() in
# python/studies.py).
# Convention: change points (true and estimated) are the 1-based index of the FIRST observation
# of the new segment.  Every method's raw output must be converted to this convention first
# (see R/methods.R and R/check_conventions.R).

rand_index <- function(n, cps_true, cps_est) {
  labels <- function(cc) {
    lab <- integer(n)
    for (z in sort(cc)) {
      z <- floor(z + 0.5)
      if (z <= n) lab[max(z, 1):n] <- lab[max(z, 1):n] + 1L
    }
    lab
  }
  a <- labels(cps_true); b <- labels(cps_est)
  tab <- table(factor(a, levels = 0:max(a)), factor(b, levels = 0:max(b)))
  comb <- function(x) sum(x * (x - 1) / 2)
  tot <- n * (n - 1) / 2
  agree <- tot + 2 * comb(tab) - comb(rowSums(tab)) - comb(colSums(tab))
  agree / tot
}

evaluate_one <- function(n, cps, est, tol) {
  K <- length(cps); Kh <- length(est)
  det <- vapply(cps, function(z) Kh > 0 && any(abs(est - z) <= tol), logical(1))
  err <- vapply(cps, function(z) if (Kh > 0) min(abs(est - z)) else NA_real_, numeric(1))
  spurious <- if (K == 0) Kh else sum(vapply(est, function(e) min(abs(e - cps)) > tol, logical(1)))
  list(Khat = Kh, diff = Kh - K, RI = rand_index(n, cps, est), det = det, err = err, spurious = spurious)
}

# res: list of evaluate_one() results for one setting.  Returns a one-row data.frame with the
# evaluation measures.
summarize_setting <- function(st, method, res, a, tol, secs) {
  reps <- length(res)
  kh <- vapply(res, `[[`, numeric(1), "Khat")
  base <- data.frame(group = st$group, study = st$study, noise = st$dep, case = st$case,
                     n = st$n, p = st$p, s = st$s, m = st$m, method = method,
                     alpha = a, tol = tol, reps = reps, mean_Khat = mean(kh),
                     sec_per_rep = mean(secs), stringsAsFactors = FALSE)
  K <- length(res[[1]]$det)
  if (K == 0) {
    base$P_noFalse <- mean(kh == 0)
    return(base)
  }
  diffs <- vapply(res, `[[`, numeric(1), "diff")
  base$K <- K
  base$MSE <- mean(diffs^2)
  base$RI <- mean(vapply(res, `[[`, numeric(1), "RI"))
  base[["n_le-3"]] <- sum(diffs <= -3); base[["n_-2"]] <- sum(diffs == -2); base[["n_-1"]] <- sum(diffs == -1)
  base[["n_0"]] <- sum(diffs == 0); base[["n_+1"]] <- sum(diffs == 1); base[["n_+2"]] <- sum(diffs == 2)
  base[["n_ge+3"]] <- sum(diffs >= 3)
  for (k in seq_len(K)) {
    dk <- vapply(res, function(r) r$det[k], logical(1))
    ek <- vapply(res, function(r) r$err[k], numeric(1))
    base[[paste0("det_z", k)]] <- mean(dk)
    base[[paste0("mae_z", k)]] <- if (any(dk)) mean(ek[dk]) else NA_real_
  }
  base$spurious_per_rep <- mean(vapply(res, `[[`, numeric(1), "spurious"))
  base$det_mean <- mean(vapply(seq_len(K), function(k) base[[paste0("det_z", k)]], numeric(1)))
  base$P_exact <- base[["n_0"]] / reps
  base
}
