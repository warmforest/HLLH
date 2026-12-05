# Wrappers for the competing methods.  Each wrapper takes an n x p data matrix X (rows = time)
# and returns the RAW change-point locations reported by the package, without boundaries.
# The conversion to the paper's convention (first index of the new segment) is done with the
# offsets estimated by R/check_conventions.R, stored in results_R/offsets.csv.
# The parameters below are those used in the paper.

suppressPackageStartupMessages({
  library(ecp)                 # e.divisive (ECP), kcpa
  library(hdbinseg)            # sbs.alg (SBS)
  library(InspectChangepoint)  # inspect (INSPECT)
  library(changepoint.geo)     # geomcp (GEOCMP)
  library(HDCD)                # ESAC
})
source("R/hllh.R")             # HLLH (port of python/hllh.py)
# Every wrapper has the signature function(X, tau = NULL); tau (true long-run s.d. of each
# component, returned by gen_new) is used only by the *_oracle variants.

MIN_SIZE <- 30

m_ECP <- function(X, tau = NULL) {
  out <- e.divisive(X, sig.lvl = 0.05, R = 199, min.size = MIN_SIZE, alpha = 1)
  est <- out$estimates
  est[!(est %in% c(1, nrow(X) + 1))]
}

m_SBS <- function(X, tau = NULL) {
  # hdbinseg expects a p x n matrix (rows = variables)
  out <- sbs.alg(t(X), cp.type = 1, temporal = TRUE, do.parallel = 0)
  as.numeric(out$ecp)
}

# INSPECT: rescale.variance() on each component and the Monte Carlo threshold compute.threshold(),
# as recommended by the package.
m_INSPECT <- function(X, tau = NULL) {
  n <- nrow(X); p <- ncol(X)
  Y <- rescale.variance(t(X))
  thr <- get_inspect_threshold(n, p)
  out <- inspect(Y, threshold = thr)
  cp <- out$changepoints
  if (is.null(cp) || length(cp) == 0) return(numeric(0))
  as.numeric(cp[, "location"])
}
.inspect_thr <- new.env()
get_inspect_threshold <- function(n, p) {   # compute.threshold is slow: cache per (n, p)
  key <- paste(n, p)
  if (is.null(.inspect_thr[[key]])) {
    # Monte Carlo threshold with its own fixed seed, so that it does not depend on which replicate
    # happens to compute it first (mclapply); the RNG state of the replicate is restored afterwards.
    old <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
    set.seed(20241 + n + 7L * p)
    .inspect_thr[[key]] <- compute.threshold(n, p)
    if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv)
  }
  .inspect_thr[[key]]
}

m_GEOCMP <- function(X, tau = NULL) {
  out <- geomcp(X, penalty = "MBIC", test.stat = "Normal", msl = MIN_SIZE, nquantiles = 1)
  cps <- sort(unique(c(out@dist.cpts, out@ang.cpts)))
  if (length(cps) <= 1) return(cps)
  keep <- c(TRUE, diff(cps) > MIN_SIZE / 3)   # merge distance/angle change points that coincide
  cps[keep]
}

# ESAC (Moen, Glad and Tveten, 2024), HDCD defaults: rescale_variance = TRUE (MAD of first
# differences), analytic penalties, NOT selection, all split points (fast = FALSE).
m_ESAC <- function(X, tau = NULL) {
  out <- ESAC(t(X))
  as.numeric(out$changepoints)
}
# Oracle-scaled variants (supplement): each component divided by its true long-run s.d. tau_l,
# package rescaling switched off.  They show how much of HLLH's advantage is due to the scale.
m_ESAC_oracle <- function(X, tau) {
  out <- ESAC(t(sweep(X, 2, tau, "/")), rescale_variance = FALSE)
  as.numeric(out$changepoints)
}

m_KCPA <- function(X, tau = NULL) {   # used only in R/demo.R
  out <- kcpa(X, L = 10, C = 1)
  as.numeric(out)
}

METHODS <- list(ECP = m_ECP, SBS = m_SBS, INSPECT = m_INSPECT, GEOCMP = m_GEOCMP, KCPA = m_KCPA,
                ESAC = m_ESAC, ESAC_oracle = m_ESAC_oracle)

# HLLH methods are specified by a string: "HLLH" (full procedure), "HLLH_first" (first pass only),
# optionally followed by ":" and parameters, e.g. "HLLH:kappa=1.5", "HLLH:kmax=0,resid=first",
# "HLLH:alpha=21", "HLLH:c=0.5" (alpha_n = floor(c (n log n)^{1/2})).  Parameters: alpha, c, d,
# kappa, tau, gamma, B, kmax, resid.  HLLH returns 1-based positions (offset 0).
make_hllh <- function(spec) {
  base <- sub(":.*$", "", spec)
  if (!base %in% c("HLLH", "HLLH_first")) stop("unknown HLLH method ", spec)
  args <- list()
  if (grepl(":", spec)) for (kv in strsplit(sub("^[^:]*:", "", spec), ",")[[1]]) {
    k <- sub("=.*$", "", kv); v <- sub("^[^=]*=", "", kv)
    if (!k %in% c("alpha", "c", "d", "kappa", "tau", "gamma", "B", "kmax", "resid")) stop("unknown HLLH parameter ", k)
    args[[k]] <- if (k == "resid") v else as.numeric(v)
  }
  arg <- function(k, default) if (is.null(args[[k]])) default else args[[k]]
  function(X, tau = NULL) {
    n <- nrow(X)
    a <- if (!is.null(args$alpha)) args$alpha else hllh_alpha(n, arg("c", 0.7))
    r <- hllh(X, a = a, d = arg("d", 0.4), kappa = arg("kappa", 2), tau = arg("tau", 2),
              gamma = arg("gamma", 0.05), B = arg("B", 100), kmax = arg("kmax", 12),
              resid = arg("resid", "liberal"), second = base == "HLLH")
    if (base == "HLLH") r$full else r$first
  }
}
get_method <- function(method) {
  if (startsWith(method, "HLLH")) return(make_hllh(method))
  f <- METHODS[[method]]
  if (is.null(f)) stop("unknown method ", method)
  f
}

# Convert raw output to "first index of the new segment" using the offsets from R/check_conventions.R.
to_paper_convention <- function(raw, method, offsets) {
  if (startsWith(method, "HLLH")) return(sort(raw))
  off <- offsets$offset[offsets$method == method]
  if (length(off) != 1) stop("no offset for ", method, ": run check_conventions.R first")
  sort(raw + off)
}
