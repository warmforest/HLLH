# Demonstration of HLLH and the competing methods (code accompanying the paper).
# Run from the repository directory:  Rscript R/demo.R
# For each generated data set, the TRUE change points are printed first; then every method is run
# and its estimates are printed in the same convention (1-based index of the first observation of
# the new segment).  KCPA is run with ecp::kcpa (at most 10 change points, cost parameter C = 1);
# the two ends of the series that kcpa also returns are not printed.
suppressPackageStartupMessages({ source("R/methods.R"); source("R/gen_designs.R"); source("R/designs_list.R") })
offsets <- if (file.exists("results_R/offsets.csv")) read.csv("results_R/offsets.csv", stringsAsFactors = FALSE) else
  data.frame(method = c("ECP", "SBS", "INSPECT", "GEOCMP", "KCPA", "ESAC"), offset = c(0, 1, 1, 1, 0, 1))
METH <- c("HLLH", "HLLH_first", "ECP", "KCPA", "SBS", "INSPECT", "ESAC", "GEOCMP")

show <- function(title, X, cps, seed = 1) {   # seed: set before each method
  cat("\n==============================================================\n", title, "\n", sep = "")
  cat(sprintf("n = %d, p = %d, alpha_n = %d\n", nrow(X), ncol(X), hllh_alpha(nrow(X))))
  cat("TRUE change points:", paste(cps, collapse = ", "), "\n")
  cat("--------------------------------------------------------------\n")
  for (m in METH) {
    set.seed(seed)
    tt <- system.time(est <- tryCatch(sort(round(to_paper_convention(get_method(m)(X), m, offsets))),
                                      error = function(e) paste("error:", conditionMessage(e))))[["elapsed"]]
    # ecp::kcpa also returns the two ends of the series (1 and n + 1); they are not change points
    if (m == "KCPA" && is.numeric(est)) est <- est[est > 1 & est <= nrow(X)]
    cat(sprintf("%-11s %6.1f s  %s\n", m, tt, if (length(est)) paste(est, collapse = ", ") else "(none)"))
  }
}

# Example 1: the motivating example of Section 1, the realization of Table 1 (same generator and seeds
# as R/toy_example.R): Gaussian AR(1) errors with coefficient 0.3 and marginal standard deviations
# 1, 1, 10, 10 (burn-in 100); components 1, 2 shift by 4 sd at 61 and return at 131; components 3, 4
# shift by 4 sd at 211 and return at 321.
set.seed(2026)
n <- 400; SD <- c(1, 1, 10, 10); phi <- 0.3; m <- n + 100; X <- matrix(0, m, 4)
for (l in 1:4) {
  z <- rnorm(m); e <- numeric(m); e[1] <- z[1]
  for (t in 2:m) e[t] <- phi * e[t - 1] + sqrt(1 - phi^2) * z[t]
  X[, l] <- e
}
X <- X[101:m, ] * rep(SD, each = n)
for (l in 1:2) { X[61:n, l] <- X[61:n, l] + 4 * SD[l]; X[131:n, l] <- X[131:n, l] - 4 * SD[l] }
for (l in 3:4) { X[211:n, l] <- X[211:n, l] + 4 * SD[l]; X[321:n, l] <- X[321:n, l] - 4 * SD[l] }
show("Example 1: motivating example (Table 1 of the paper)", X, c(61, 131, 211, 321), seed = 2027)

# Example 2: block E2 of Section 6 with p = 200: t_3 noise, scales log-uniform on [0.1, 10],
# five components change at each change point by two long-run standard deviations
set.seed(7)
d <- gen_new(500, 200, "t3", 5, 2)
show("Example 2: heavy-tailed noise (block E2, p = 200, s = 5, m = 2)", d$X, d$cps)
