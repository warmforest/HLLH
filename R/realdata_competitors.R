# HLLH and the competing methods on the DJIA data (Supplementary Section S7).
#   data/DJIA_weekly.csv (date + 29 returns): weekly returns and absolute returns.
# Output: results_R/realdata_competitors.csv (one row per method x data set x change point).
source("R/methods.R")
offsets <- read.csv("results_R/offsets.csv", stringsAsFactors = FALSE)
methods <- c("HLLH_first", "HLLH", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP")
rows <- list()
run_one <- function(name, dates, X) {
  for (meth in methods) {
    set.seed(2026)   # ECP permutations, SBS bootstrap, INSPECT threshold: reproducible
    tt <- system.time(est <- tryCatch(round(to_paper_convention(get_method(meth)(X), meth, offsets)),
                                      error = function(e) structure(conditionMessage(e), class = "err")))[["elapsed"]]
    if (inherits(est, "err")) {
      cat(sprintf("%s / %s: error %s\n", name, meth, est)); rows[[length(rows) + 1]] <<- data.frame(
        data = name, method = meth, n = nrow(X), p = ncol(X), K = NA, index_1based = NA, date = NA, secs = tt, note = as.character(est))
      next
    }
    est <- est[est >= 1 & est <= nrow(X)]
    cat(sprintf("%s / %s (%.1f s): K = %d: %s\n", name, meth, tt, length(est), paste(dates[est], collapse = ", ")))
    rows[[length(rows) + 1]] <<- if (length(est)) data.frame(data = name, method = meth, n = nrow(X), p = ncol(X), K = length(est),
      index_1based = est, date = dates[est], secs = tt, note = "") else
      data.frame(data = name, method = meth, n = nrow(X), p = ncol(X), K = 0, index_1based = NA, date = NA, secs = tt, note = "")
  }
}
if (file.exists("data/DJIA_weekly.csv")) {
  d <- read.csv("data/DJIA_weekly.csv", check.names = FALSE)
  d <- d[order(as.Date(d[[1]])), ]
  X <- as.matrix(d[, -1]); X <- X[, colSums(is.na(X)) == 0]
  run_one("DJIA returns", format(as.Date(d[[1]])), X)
  run_one("DJIA absolute returns", format(as.Date(d[[1]])), abs(X))
}
if (length(rows)) write.csv(do.call(rbind, rows), "results_R/realdata_competitors.csv", row.names = FALSE)
