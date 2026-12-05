# Data generators for the simulation designs of Section 6 and Supplementary Sections S5 and S6;
# all methods are applied to the same generated data.
# This is a line-by-line translation of noise(), mean_matrix() and dependent_study1() in
# python/studies.py.  R/check_generators.R and R/compare_generators.R compare its
# segment means and variances with those of the Python generators (results/simulations/gen_check_*.csv).
#
# Change points are given as the 1-based index of the first observation of each new segment.

parts <- function(p) {
  q <- p %/% 3
  list(P1 = seq_len(q), P2 = (q + 1):(p - q), P3 = (p - q + 1):p)
}

# Noise of Studies 1-3.  study = 1, 2 or 3; dep = "iid", "ar1" or "ma1".
gen_noise <- function(n, p, study, dep = "iid") {
  pp <- parts(p)
  eta <- matrix(0, n + 1, p)
  if (study == 3) {
    eta[] <- rnorm((n + 1) * p)
  } else {
    sd1 <- if (study == 1) 1 else 2
    eta[, pp$P1] <- sd1 * rnorm((n + 1) * length(pp$P1))
    eta[, pp$P2] <- 0.5 * rnorm((n + 1) * length(pp$P2))
    eta[, pp$P3] <- runif((n + 1) * length(pp$P3), -1, 1)
  }
  if (dep == "iid") return(eta[-1, , drop = FALSE])
  coef <- runif(p, 0.6, 0.9)
  if (dep == "ma1") return(eta[-1, , drop = FALSE] + sweep(eta[-(n + 1), , drop = FALSE], 2, coef, "*"))
  e <- matrix(0, n, p)                      # AR(1) started from the stationary distribution
  e[1, ] <- eta[1, ] / sqrt(1 - coef^2)
  for (t in 2:n) e[t, ] <- coef * e[t - 1, ] + eta[t, ]
  e
}

# Mean matrix of Studies 1-3.  case = "sparse" or "dense" (Studies 2 and 3);
# mult = NULL gives the original Study 1 jumps (0.2), mult = m gives jumps of m noise s.d.
gen_mean <- function(n, p, study, case = "-", mult = NULL) {
  pp <- parts(p)
  cps <- if (n == 250) c(60, 115, 180) else c(100, 200, 300, 400)
  mu <- matrix(0.1, n, p)
  rows <- function(k) cps[k]:n
  if (study == 1) {
    sig <- rep(1, p); sig[pp$P2] <- 0.5; sig[pp$P3] <- 1 / sqrt(3)
    jump <- if (is.null(mult)) rep(0.2, p) else mult * sig
    j1 <- pp$P1[1:5]
    mu[rows(1), j1] <- sweep(mu[rows(1), j1, drop = FALSE], 2, jump[j1])
    mu[rows(2), pp$P2] <- sweep(mu[rows(2), pp$P2, drop = FALSE], 2, jump[pp$P2])
    mu[rows(3), pp$P3] <- sweep(mu[rows(3), pp$P3, drop = FALSE], 2, jump[pp$P3])
    if (n == 500) {
      j4 <- pp$P1[-(1:5)]
      mu[rows(4), j4] <- sweep(mu[rows(4), j4, drop = FALSE], 2, jump[j4])
    }
  } else {
    mu[, pp$P1] <- 1
    if (case == "sparse") {
      mu[rows(1), pp$P1[1:5]] <- -1
      mu[rows(2), pp$P2[1:5]] <- -0.1
      mu[rows(3), pp$P3[1:5]] <- -0.1
      if (n == 500) {
        mu[rows(4), pp$P1[-(1:5)]] <- -1
        mu[rows(4), pp$P3[1:5]] <- 0.1
      }
    } else {
      mu[rows(1), pp$P1] <- -1
      mu[rows(2), ] <- -0.1
      mu[rows(3), pp$P2] <- 0.1
      if (n == 500) mu[rows(4), ] <- -0.1
    }
  }
  list(mu = mu, cps = cps)
}

# Study 1 mean structure with AR(1)/MA(1) noise (N(0,1) innovations) and jumps of mult long-run s.d.
gen_study1_dep <- function(n, p, dep, mult) {
  coef <- runif(p, 0.6, 0.9)
  eta <- matrix(rnorm((n + 1) * p), n + 1, p)
  if (dep == "ar1") {
    E <- matrix(0, n, p)
    E[1, ] <- eta[1, ] / sqrt(1 - coef^2)
    for (t in 2:n) E[t, ] <- coef * E[t - 1, ] + eta[t, ]
    tau <- 1 / (1 - coef)
  } else {
    E <- eta[-1, , drop = FALSE] + sweep(eta[-(n + 1), , drop = FALSE], 2, coef, "*")
    tau <- 1 + coef
  }
  pp <- parts(p)
  cps <- if (n == 250) c(60, 115, 180) else c(100, 200, 300, 400)
  mu <- matrix(0, n, p)
  shift <- function(M, k, idx) { M[cps[k]:n, idx] <- sweep(M[cps[k]:n, idx, drop = FALSE], 2, mult * tau[idx]); M }
  mu <- shift(mu, 1, pp$P1[1:5]); mu <- shift(mu, 2, pp$P2); mu <- shift(mu, 3, pp$P3)
  if (n == 500) mu <- shift(mu, 4, pp$P1[-(1:5)])
  list(X = mu + E, cps = cps)
}

# One data set for a design label:
#   study in {"S1","S2","S3","S1dep","null"}, dep in {"iid","ar1","ma1"},
#   case in {"-","sparse","dense","x1","x2","x4"}.
gen_design <- function(study, dep, case, n, p) {
  if (study == "null") return(list(X = gen_noise(n, p, 2, dep), cps = integer(0)))
  if (study == "S1dep") return(gen_study1_dep(n, p, dep, as.numeric(sub("x", "", case))))
  s <- as.integer(substr(study, 2, 2))
  mult <- if (grepl("^x", case)) as.numeric(sub("x", "", case)) else NULL
  m <- gen_mean(n, p, s, case, mult)
  list(X = m$mu + gen_noise(n, p, s, dep), cps = m$cps)
}

# ---------------------------------------------------------------------------------------------
# Additional designs (translation of python/designs_supp.py)
# ---------------------------------------------------------------------------------------------

cps_for <- function(n) if (n == 250) c(60, 115, 180) else c(100, 200, 300, 400)

study1_noise <- function(n, p) {
  q <- p %/% 3
  E <- matrix(0, n, p)
  E[, 1:q] <- rnorm(n * q)
  E[, (q + 1):(p - q)] <- 0.5 * rnorm(n * (p - 2 * q))
  E[, (p - q + 1):p] <- runif(n * q, -1, 1)
  sd <- rep(1, p); sd[(q + 1):(p - q)] <- 0.5; sd[(p - q + 1):p] <- 1 / sqrt(3)
  list(E = E, sd = sd)
}

add_changes <- function(X, cps, comp_sets, jump) {
  n <- nrow(X)
  for (k in seq_along(cps)) {
    comps <- comp_sets[[k]]
    sgn <- sample(c(-1, 1), length(comps), replace = TRUE)
    X[cps[k]:n, comps] <- sweep(X[cps[k]:n, comps, drop = FALSE], 2, sgn * jump[comps], "+")
  }
  X
}

# Grid design: each change affects s components drawn at random (independently across change
# points), jump m * sd with a random sign; noise of Study 1.
gen_grid <- function(n, p, s, m) {
  nz <- study1_noise(n, p)
  cps <- cps_for(n)
  comp_sets <- lapply(cps, function(z) sample.int(p, s))
  list(X = add_changes(nz$E, cps, comp_sets, m * nz$sd), cps = cps)
}

# Strongly heterogeneous noise: sigma_l log-uniform on [0.1, 10]; changes in s components drawn
# from the 20% of components with the smallest sigma_l; jump m * tau_l (tau_l long-run s.d.).
# s = 0 gives the null design.
gen_hetero <- function(n, p, s, m, dep = "iid", frac = 0.2) {
  sig <- exp(runif(p, log(0.1), log(10)))
  eta <- matrix(rnorm((n + 1) * p), n + 1, p)
  if (dep == "iid") {
    E <- sweep(eta[-1, , drop = FALSE], 2, sig, "*")
    tau <- sig
  } else {
    phi <- runif(p, 0.6, 0.9)
    E <- matrix(0, n, p)
    E[1, ] <- eta[1, ] / sqrt(1 - phi^2)
    for (t in 2:n) E[t, ] <- phi * E[t - 1, ] + eta[t, ]
    E <- sweep(E, 2, sig, "*")
    tau <- sig / (1 - phi)
  }
  if (s == 0) return(list(X = E, cps = integer(0)))
  cps <- cps_for(n)
  low <- order(sig)[seq_len(floor(frac * p))]
  comp_sets <- lapply(cps, function(z) low[sample.int(length(low), s)])
  list(X = add_changes(E, cps, comp_sets, m * tau), cps = cps)
}

# One data set for a row of the setting list in designs_list.R.
gen_any <- function(st) {
  if (st$group %in% c("null", "calibrated", "original"))
    return(gen_design(st$study, st$dep, st$case, st$n, st$p))
  if (st$group == "grid") return(gen_grid(st$n, st$p, st$s, st$m))
  if (st$group == "hetero") return(gen_hetero(st$n, st$p, st$s, st$m, st$dep))
  if (st$group == "crossdep") return(gen_crossdep(st$n, st$p, st$dep, st$m))
  if (st$group %in% c("new", "new5000")) return(gen_new(st$n, st$p, st$dep, st$s, st$m))
  if (st$group == "garch") return(gen_garch(st$n, st$p, st$dep, st$s, st$m))
  stop("unknown group ", st$group)
}

# ---------------------------------------------------------------------------------------------
# Cross-sectionally dependent noise (Supplementary Section S5, Table S9; translation of
# crossdep_noise/crossdep_data in python/designs_supp.py).  Unit marginal variance, independent over time.
# ---------------------------------------------------------------------------------------------
crossdep_noise <- function(n, p, kind) {
  U <- matrix(rnorm(n * p), n, p)
  if (startsWith(kind, "toep")) {
    rho <- as.numeric(sub("toep", "", kind))
    E <- matrix(0, n, p); E[, 1] <- U[, 1]
    cc <- sqrt(1 - rho^2)
    for (l in 2:p) E[, l] <- rho * E[, l - 1] + cc * U[, l]
    return(E)
  }
  if (startsWith(kind, "equi")) {
    rho <- as.numeric(sub("equi", "", kind))
    f <- rnorm(n)
    return(sqrt(rho) * f + sqrt(1 - rho) * U)
  }
  if (kind == "factor3") {
    Fm <- matrix(rnorm(n * 3), n, 3); lam <- matrix(rnorm(3 * p), 3, p)
    return(sweep(Fm %*% lam + U, 2, sqrt(1 + colSums(lam^2)), "/"))
  }
  stop("unknown kind ", kind)
}

# Study 1 change structure with jumps of m noise s.d. (z1: first five components; z2: Part 2;
# z3: Part 3; z4 (n = 500): the remaining components of Part 1); m = 0 gives the null design.
gen_crossdep <- function(n, p, kind, m) {
  E <- crossdep_noise(n, p, kind)
  if (m == 0) return(list(X = E, cps = integer(0)))
  q <- p %/% 3; cps <- cps_for(n)
  sets <- list(1:5, (q + 1):(p - q), (p - q + 1):p)
  if (n == 500) sets[[4]] <- 6:q
  for (k in seq_along(sets)) E[cps[k]:n, sets[[k]]] <- E[cps[k]:n, sets[[k]]] - m
  list(X = E, cps = cps)
}

# ---------------------------------------------------------------------------------------------
# Section 6 designs, blocks E1-E6 (translation of python/designs_panel.py and designs_sec6.py).
# Component scales sigma_l ~ log-uniform[0.1, 10]; each change point affects s components drawn at
# random (independently across change points), jump +-m tau_l, tau_l = long-run s.d. of component l.
# Returns list(X, cps, tau); tau is used only by the oracle-scaled competitors.
# ---------------------------------------------------------------------------------------------
panel_noise <- function(n, p, dep) {        # dep: "iidG", "arG" (Gaussian), "iid", "ar" (mixed tails)
  sig <- exp(runif(p, log(0.1), log(10)))
  q <- p %/% 3
  if (endsWith(dep, "G")) {
    eta <- matrix(rnorm(n * p), n, p); dep <- sub("G$", "", dep)
  } else {
    eta <- matrix(0, n, p)
    eta[, 1:q] <- rnorm(n * q)
    eta[, (q + 1):(2 * q)] <- rt(n * q, 5) / sqrt(5 / 3)
    eta[, (2 * q + 1):p] <- runif(n * (p - 2 * q), -sqrt(3), sqrt(3))
  }
  if (dep == "iid") return(list(E = sweep(eta, 2, sig, "*"), tau = sig))
  phi <- runif(p, 0, 0.8)
  E <- matrix(0, n, p); E[1, ] <- eta[1, ] / sqrt(1 - phi^2)
  for (t in 2:n) E[t, ] <- phi * E[t - 1, ] + eta[t, ]
  list(E = sweep(E, 2, sig, "*"), tau = sig / (1 - phi))
}

noise_new <- function(n, p, noise) {
  if (noise == "G-iid") return(panel_noise(n, p, "iidG"))
  if (noise == "G-ar") return(panel_noise(n, p, "arG"))
  if (noise == "mixed-ar") return(panel_noise(n, p, "ar"))
  sig <- exp(runif(p, log(0.1), log(10)))
  if (noise %in% c("t5", "t3")) {
    df <- as.numeric(substr(noise, 2, 2))
    return(list(E = sweep(matrix(rt(n * p, df), n, p) / sqrt(df / (df - 2)), 2, sig, "*"), tau = sig))
  }
  if (noise %in% c("equi0.3", "factor3")) return(list(E = sweep(crossdep_noise(n, p, noise), 2, sig, "*"), tau = sig))
  stop("unknown noise ", noise)
}

# Transient changes (block E5): nb bumps of length L = n %/% (2 nb + 1), each in its own random set
# of s components; with n = 700: rows 101-200, 301-400, 501-600, change points 101,201,...,601.
gen_bump <- function(n, p, dep, s, m, nb = 3) {
  nz <- panel_noise(n, p, dep); E <- nz$E
  L <- n %/% (2 * nb + 1); cps <- integer(0)
  for (k in 0:(nb - 1)) {
    a0 <- L * (2 * k + 1)                       # 0-based start, as in Python
    comps <- sample.int(p, s)
    jump <- sample(c(-1, 1), s, replace = TRUE) * m * nz$tau[comps]
    E[(a0 + 1):(a0 + L), comps] <- sweep(E[(a0 + 1):(a0 + L), comps, drop = FALSE], 2, jump, "+")
    cps <- c(cps, a0 + 1, a0 + L + 1)
  }
  list(X = E, cps = cps, tau = nz$tau)
}

gen_new <- function(n, p, noise, s, m) {
  if (startsWith(noise, "bump-")) return(gen_bump(n, p, sub("bump-", "", noise), s, m))
  nz <- noise_new(n, p, noise); E <- nz$E
  if (s == 0) return(list(X = E, cps = integer(0), tau = nz$tau))
  cps <- cps_for(n)
  for (z in cps) {
    comps <- sample.int(p, s)
    jump <- sample(c(-1, 1), s, replace = TRUE) * m * nz$tau[comps]
    E[z:n, comps] <- sweep(E[z:n, comps, drop = FALSE], 2, jump, "+")
  }
  list(X = E, cps = cps, tau = nz$tau)
}

# ---------------------------------------------------------------------------------------------
# Volatility clustering and long memory (translation of python/designs_garch.py).
#   garch-ind    independent GARCH(1,1) per component: s2_t = 0.05 + 0.10 e2_{t-1} + 0.85 s2_{t-1}
#   garch-common one GARCH(1,1) volatility shared by all components
#   arfima0.3    ARFIMA(0, 0.3, 0) per component, MA(infinity) truncated at 2000 lags
# Component scales log-uniform on [0.1, 10]; returns list(X, cps, tau).
# ---------------------------------------------------------------------------------------------
garch_vol <- function(n, k, omega = 0.05, al = 0.10, be = 0.85, burn = 500) {
  z <- matrix(rnorm((n + burn) * k), n + burn, k)
  s2 <- rep(omega / (1 - al - be), k)
  v <- matrix(0, n + burn, k)
  for (t in 1:(n + burn)) {
    v[t, ] <- sqrt(s2)
    e <- v[t, ] * z[t, ]
    s2 <- omega + al * e^2 + be * s2
  }
  v[(burn + 1):(n + burn), , drop = FALSE]
}

noise_garch <- function(n, p, noise) {
  if (noise %in% c("garch-ind", "garch-common")) {
    sig <- exp(runif(p, log(0.1), log(10)))
    v <- garch_vol(n, if (noise == "garch-ind") p else 1)
    E <- matrix(rnorm(n * p), n, p) * (if (ncol(v) == 1) as.vector(v) else v)
    return(list(E = E * rep(sig, each = n), tau = sig))
  }
  if (noise == "arfima0.3") {
    sig <- exp(runif(p, log(0.1), log(10)))
    d <- 0.3; L <- 2000
    j <- 1:(L - 1); psi <- c(1, cumprod((j - 1 + d) / j))
    z <- matrix(rnorm((n + L - 1) * p), n + L - 1, p)
    nf <- 2^ceiling(log2(n + 2 * L - 2))                # linear convolution by FFT
    zp <- rbind(z, matrix(0, nf - nrow(z), p))
    conv <- Re(mvfft(mvfft(zp) * fft(c(psi, rep(0, nf - L))), inverse = TRUE)) / nf
    E <- conv[L:(L + n - 1), , drop = FALSE] / sqrt(sum(psi^2))
    return(list(E = E * rep(sig, each = n), tau = sig))
  }
  noise_new(n, p, noise)
}

gen_garch <- function(n, p, noise, s, m) {
  nz <- noise_garch(n, p, noise); E <- nz$E
  if (s == 0) return(list(X = E, cps = integer(0), tau = nz$tau))
  cps <- cps_for(n)
  for (z in cps) {
    comps <- sample.int(p, s)
    jump <- sample(c(-1, 1), s, replace = TRUE) * m * nz$tau[comps]
    E[z:n, comps] <- sweep(E[z:n, comps, drop = FALSE], 2, jump, "+")
  }
  list(X = E, cps = cps, tau = nz$tau)
}
