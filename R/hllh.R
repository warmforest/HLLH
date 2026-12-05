# HLLH in R: line-by-line port of the reference implementation python/hllh.py and python/lrv.py
# (default procedure of the paper: two-step residual long-run scale, IDEA with log(np), HbAG with
# tau = 2, liberal pass with log n, AR(k <= 12) sieve permutation second pass, step-down test).
#
# Positions are 0-based INSIDE this file, exactly as in the Python code: an estimate e means that
# the new segment starts at observation e + 1 (1-based).  hllh() returns 1-based positions (the
# convention of the paper and of R/metrics.R).
#
# Randomness: only the B permutations of the second pass are random.  They are drawn with
# sample.int() from the current R random number stream, so the result is reproducible after
# set.seed().  For the comparison with Python (verify/verify_hllh.R), the permutations can be
# supplied through the argument `perms` (B x n_e matrix of 0-based row indices).

hllh_alpha <- function(n, c = 0.7) floor(c * sqrt(n * log(n)))

col_cumsum0 <- function(X) rbind(0, apply(X, 2, cumsum))

# |D(i)|, i = 0, ..., n - 2a (rows), for every column.
mosum_abs <- function(X, a) {
  n <- nrow(X); Cs <- col_cumsum0(X)
  i <- 0:(n - 2 * a)
  abs(((Cs[i + a + 1, , drop = FALSE] - Cs[i + 1, , drop = FALSE]) -
       (Cs[i + 2 * a + 1, , drop = FALSE] - Cs[i + a + 1, , drop = FALSE])) / a)
}

# Algorithm 1 (IDEA) on every column with noise scales sc; truncation kappa * sc * sqrt(logterm / a).
# Returns a list (one element per column) of sorted 0-based estimates.
idea_matrix <- function(X, a, sc, d = 0.4, kappa = 2, logterm = NULL) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  if (is.null(logterm)) logterm <- log(n)
  D <- mosum_abs(X, a)
  Nr <- nrow(D); m <- Nr - a
  s <- sc / sqrt(n)
  c1 <- kappa * sc * sqrt(logterm / a)
  Dm <- D[1:m, , drop = FALSE]
  Da <- D[(a + 1):(a + m), , drop = FALSE]
  ridge <- ifelse(Dm > rep(c1, each = m), rep(s, each = m), rep(n * s, each = m))
  Tr <- (Da + ridge) / (Dm + ridge)
  alive <- matrix(FALSE, Nr, p)
  alive[1:m, ] <- !is.na(Tr) & Tr < d                    # NaN (zero scale) never qualifies, as in Python
  est <- rep(list(numeric(0)), p)
  rows <- seq_len(Nr)
  repeat {
    act <- which(colSums(alive) > 0)
    if (!length(act)) break
    Dsub <- D[, act, drop = FALSE]
    Dsub[!alive[, act, drop = FALSE]] <- -Inf
    j <- max.col(t(Dsub), ties.method = "first")          # first row with the largest |D|
    for (q in seq_along(act)) est[[act[q]]] <- c(est[[act[q]]], j[q] - 1 + a)
    alive[, act] <- alive[, act, drop = FALSE] & (abs(outer(rows, j, "-")) > a)
  }
  lapply(est, sort)
}

# Algorithm 3 (HbAG): count threshold tau, window h = floor(a / 4), removal radius 1.8 a.
hbag <- function(est, a, tau = 2, h = NULL, radius = 1.8) {
  if (is.null(h)) h <- a %/% 4
  pooled <- as.numeric(unlist(est))
  if (!length(pooled)) return(list(zbar = numeric(0), centres = numeric(0)))
  rem <- pooled; centres <- numeric(0)
  while (length(rem)) {
    cnt <- vapply(rem, function(x) sum(abs(rem - x) <= h), numeric(1))
    j <- order(-cnt, rem)[1]                                 # largest count, ties: smallest location
    if (cnt[j] < tau) break
    centres <- c(centres, rem[j])
    rem <- rem[abs(rem - rem[j]) > radius * a]
  }
  zbar <- vapply(centres, function(zc) mean(pooled[abs(pooled - zc) <= a]), numeric(1))
  list(zbar = sort(zbar), centres = sort(centres))
}

# ---------------------------------------------------------------------------------------------
# Long-run scale (python/lrv.py: diff_autocorr, lag_msd, lrv_auto,
# andrews_lrv, residual_scale)
# ---------------------------------------------------------------------------------------------
col_median <- function(M) apply(M, 2, median)

diff_autocorr <- function(X, clip = 4) {
  dd <- diff(X)
  med <- col_median(dd)
  dc <- dd - rep(med, each = nrow(dd))
  s <- col_median(abs(dc)) / 0.6745
  lim <- rep(clip * s, each = nrow(dd))
  dc <- pmin(pmax(dc, -lim), lim)
  colSums(dc[-1, , drop = FALSE] * dc[-nrow(dc), , drop = FALSE]) / colSums(dc * dc)
}

lag_msd <- function(X, h, q = 0.25) {
  n <- nrow(X)
  d <- X[(h + 1):n, , drop = FALSE] - X[1:(n - h), , drop = FALSE]
  apply(d * d, 2, quantile, probs = q, names = FALSE, type = 7) / qchisq(q, 1)
}

lrv_auto_q <- function(X, a, clip = 4) {
  n <- nrow(X); p <- ncol(X); hmax <- max(1, a)
  phi <- 1 + 2 * diff_autocorr(X, clip)
  phi[is.na(phi)] <- 0                                     # constant columns
  phi <- pmin(pmax(phi, 0), 0.97)
  A <- 4 * phi^2 / ((1 - phi)^2 * (1 + phi)^2)
  H <- pmin(floor(1.1447 * (A * n)^(1 / 3)), hmax %/% 2)
  L <- pmax(1, 2 * H)
  G <- matrix(0, hmax, p)
  for (h in seq_len(max(L))) {
    cols <- which(h <= H | h == L | h == 1)
    if (length(cols)) G[h, cols] <- 0.5 * lag_msd(X[, cols, drop = FALSE], h)
  }
  g0 <- G[cbind(L, seq_len(p))]
  hs <- seq_len(hmax)
  W <- outer(hs, H, function(hh, HH) ifelse(hh <= HH, 1 - hh / (HH + 1), 0))
  tau2 <- g0 + 2 * colSums(W * (rep(g0, each = hmax) - G))
  pmax(tau2, G[1, ])
}

andrews_lrv <- function(R, a) {
  n <- nrow(R)
  g <- function(h) colSums(R[(h + 1):n, , drop = FALSE] * R[1:(n - h), , drop = FALSE]) / n
  g0 <- g(0)
  phi <- pmin(pmax(g(1) / g0, 0), 0.97)
  phi[is.na(phi)] <- 0
  A <- 4 * phi^2 / ((1 - phi)^2 * (1 + phi)^2)
  H <- pmin(floor(1.1447 * (A * n)^(1 / 3)), a %/% 2)
  tau2 <- g0
  if (max(H) >= 1) for (h in 1:max(H)) tau2 <- tau2 + 2 * ifelse(h <= H, 1 - h / (H + 1), 0) * g(h)
  pmax(tau2, 1e-12)
}

residuals_from_estimates <- function(X, est) {
  n <- nrow(X); R <- X
  for (l in seq_len(ncol(X))) {
    cp <- est[[l]]; cp <- cp[cp > 0 & cp < n]
    b <- c(0, trunc(cp), n)
    for (k in seq_len(length(b) - 1)) {
      idx <- (b[k] + 1):b[k + 1]
      R[idx, l] <- X[idx, l] - mean(X[idx, l])
    }
  }
  R
}

# Two-step long-run scale: pilot = robust automatic-bandwidth long-run s.d. (truncated to
# [sigma_hat^2, 1e4 sigma_hat^2]); first pass with the pilot; Bartlett/Andrews estimate from the residuals.
residual_scale <- function(X, a, d = 0.4, kappa = 2, logterm = log(nrow(X) * ncol(X))) {
  n <- nrow(X); m2 <- (n %/% 2) * 2
  odd <- seq(1, m2, by = 2)
  s2 <- colSums((X[odd, , drop = FALSE] - X[odd + 1, , drop = FALSE])^2) / n
  pilot2 <- pmin(pmax(lrv_auto_q(X, a), s2), 1e4 * s2)
  R <- residuals_from_estimates(X, idea_matrix(X, a, sqrt(pilot2), d, kappa, logterm))
  sqrt(andrews_lrv(R, a))
}

# ---------------------------------------------------------------------------------------------
# Second pass: AR sieve permutation and step-down test
# ---------------------------------------------------------------------------------------------
ar_sieve <- function(R, kmax = 12) {
  n <- nrow(R); p <- ncol(R)
  Rc <- R - rep(colMeans(R), each = n)
  g <- matrix(0, kmax + 1, p)
  for (j in 0:kmax) g[j + 1, ] <- colMeans(Rc[(j + 1):n, , drop = FALSE] * Rc[1:(n - j), , drop = FALSE])
  v <- pmax(g[1, ], 1e-12)
  phi <- matrix(0, kmax, p); best <- matrix(0, kmax, p)
  aic_best <- n * log(v)
  for (k in 1:kmax) {
    acc <- if (k == 1) g[2, ] else g[k + 1, ] - colSums(phi[1:(k - 1), , drop = FALSE] * g[k:2, , drop = FALSE])
    refl <- pmin(pmax(acc / v, -0.99), 0.99)
    new <- phi
    new[k, ] <- refl
    if (k > 1) new[1:(k - 1), ] <- phi[1:(k - 1), , drop = FALSE] - rep(refl, each = k - 1) * phi[(k - 1):1, , drop = FALSE]
    phi <- new
    v <- v * (1 - refl^2)
    aic <- n * log(pmax(v, 1e-12)) + 2 * k
    better <- aic < aic_best
    best[, better] <- phi[, better, drop = FALSE]
    aic_best <- ifelse(better, aic, aic_best)
  }
  best
}

sieve_innovations <- function(R, phi) {
  k <- nrow(phi); n <- nrow(R)
  Rc <- R - rep(colMeans(R), each = n)
  e <- Rc[(k + 1):n, , drop = FALSE]
  for (j in 1:k) e <- e - rep(phi[j, ], each = n - k) * Rc[(k + 1 - j):(n - j), , drop = FALSE]
  e - rep(colMeans(e), each = n - k)
}

# AR filter applied to the permuted innovations repeated twice; the last n values are kept.
sieve_rebuild <- function(e_perm, phi, n) {
  ee <- rbind(e_perm, e_perm); Ne <- nrow(ee)
  y <- ee
  for (l in which(colSums(phi != 0) > 0))                  # columns with AR order 0 are unchanged
    y[, l] <- stats::filter(ee[, l], phi[, l], method = "recursive")
  y[(Ne - n + 1):Ne, , drop = FALSE]
}

window_counts <- function(est, n, h) {
  pts <- as.numeric(unlist(est))
  cnt <- if (length(pts)) tabulate(pmin(pmax(round(pts), 0), n - 1) + 1, nbins = n) else integer(n)
  cs <- c(0, cumsum(cnt))
  t <- 0:(n - 1)
  cs[pmin(t + h + 1, n) + 1] - cs[pmax(t - h, 0) + 1]
}

sieve_window_counts <- function(R, a, sc, B = 100, kmax = 12, d = 0.4, kappa = 2, perms = NULL) {
  n <- nrow(R); h <- a %/% 4
  if (kmax > 0) {
    phi <- ar_sieve(R, kmax); e <- sieve_innovations(R, phi)
  } else {
    phi <- NULL; e <- R - rep(colMeans(R), each = n)
  }
  W <- matrix(0, B, n); P <- matrix(FALSE, B, n)
  for (b in seq_len(B)) {
    idx <- if (is.null(perms)) sample.int(nrow(e)) else perms[b, ] + 1
    pe <- e[idx, , drop = FALSE]
    y <- if (kmax > 0) sieve_rebuild(pe, phi, n) else pe
    est <- idea_matrix(y, a, sc, d, kappa, log(n))
    W[b, ] <- window_counts(est, n, h)
    pts <- as.numeric(unlist(est))
    if (length(pts)) P[b, pmin(pmax(pts, 0), n - 1) + 1] <- TRUE
  }
  list(W = W, P = P, phi = phi)
}

stepdown_permutation <- function(lib, a, n, strict, WP, level = 0.05, radius = 1.8, max_iter = 50) {
  W <- WP$W; Wp <- WP$P; h <- a %/% 4
  pooled <- as.numeric(unlist(lib))
  if (!length(pooled)) return(list(zbar = numeric(0), pvals = numeric(0)))
  rem <- sort(pooled); E <- strict
  for (s0 in E) rem <- rem[abs(rem - s0) > radius * a]
  tt <- 0:(n - 1); B <- nrow(W)
  cent <- numeric(0); pvals <- numeric(0)
  for (it in seq_len(max_iter)) {
    if (!length(rem)) break
    U <- tt >= a & tt <= n - a
    for (s0 in E) U <- U & abs(tt - s0) > a
    if (!any(U)) break
    Z <- W[, U, drop = FALSE]; Z[!Wp[, U, drop = FALSE]] <- 0
    M <- apply(Z, 1, max)
    present <- logical(n); present[pmin(pmax(round(rem), 0), n - 1) + 1] <- TRUE
    obs <- ifelse(U & present, window_counts(list(rem), n, h), -1)
    k <- which.max(obs) - 1
    pv <- (1 + sum(M >= obs[k + 1])) / (B + 1)
    pvals <- c(pvals, pv)
    if (obs[k + 1] < 2 || pv > level) break
    cent <- c(cent, k); E <- c(E, k)
    rem <- rem[abs(rem - k) > radius * a]
  }
  zbar <- sort(vapply(cent, function(cc) mean(pooled[abs(pooled - cc) <= a]), numeric(1)))
  list(zbar = zbar, pvals = pvals)
}

# ---------------------------------------------------------------------------------------------
# Full procedure.  X: n x p data matrix.  Returns list(first, full) of 1-based change points
# (first pass only / full procedure), the scales and alpha_n; debug = TRUE adds the intermediate
# quantities used by verify/verify_hllh.R.
# ---------------------------------------------------------------------------------------------
hllh <- function(X, a = NULL, d = 0.4, kappa = 2, tau = 2, gamma = 0.05, B = 100, kmax = 12,
                 resid = "liberal", second = TRUE, perms = NULL, debug = FALSE) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- nrow(X); p <- ncol(X)
  if (is.null(a)) a <- hllh_alpha(n)
  L <- log(n * p)
  sc <- residual_scale(X, a, d, kappa, L)
  comp <- idea_matrix(X, a, sc, d, kappa, L)
  z1 <- hbag(comp, a, tau)$zbar
  out <- list(first = z1 + 1, full = z1 + 1, scale = sc, alpha = a)
  if (debug) out$comp <- comp
  if (!second) return(out)
  lib <- idea_matrix(X, a, sc, d, kappa, log(n))
  R <- residuals_from_estimates(X, if (resid == "liberal") lib else comp)
  WP <- sieve_window_counts(R, a, sc, B, kmax, d, kappa, perms)
  sd <- stepdown_permutation(lib, a, n, z1, WP, level = gamma)
  extra <- sd$zbar
  extra <- extra[vapply(extra, function(z) all(abs(z - z1) > a), logical(1))]
  out$full <- sort(c(z1, extra)) + 1
  if (debug) out <- c(out, list(lib = lib, R = R, W = WP$W, P = WP$P, phi = WP$phi, pvals = sd$pvals, extra = extra))
  out
}
