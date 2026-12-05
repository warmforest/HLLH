# MIT Reality Mining daily proximity networks (Section 7.1): HLLH and the competing methods.
# Data: data/mit/mit_daily.rds (A: 93 x 93 x 314 binary symmetric adjacency arrays, dates), built
# from the official mit.csv of Zhang et al. (2024, JCGS) for 2004-08-23 to 2005-07-14 (314 days
# with records; 12 days without records are skipped, so indices are mapped to dates through
# d$dates).  Each network is reduced to its upper triangle (i < j, 4278 dyads, in the row-major
# order used by python/make_reference.py) and dyads that never change are removed.
# Reference dates: data/mit/reference_dates.csv (MIT academic calendar 2004-05, fixed in advance).
# Output: results_R/realdata_mit.csv (estimates) and results_R/realdata_mit_summary.csv.
source("R/methods.R")
offsets <- read.csv("results_R/offsets.csv", stringsAsFactors = FALSE)
d <- readRDS("data/mit/mit_daily.rds")
A <- d$A; n <- dim(A)[3]; dates <- as.Date(d$dates)
lt <- lower.tri(matrix(0, 93, 93))
X <- t(vapply(seq_len(n), function(t) as.numeric(t(A[, , t])[lt]), numeric(sum(lt))))   # n x 4278
X <- X[, apply(X, 2, sd) > 0]
cat(sprintf("MIT: n = %d days, p = %d dyads (non-constant), alpha_n = %d\n", n, ncol(X), hllh_alpha(n)))
if (file.exists("verify/case8_X.csv")) {                 # same matrix as the verified reference case
  Xr <- as.matrix(read.csv("verify/case8_X.csv", header = FALSE))
  cat("identical to verify/case8_X.csv:", identical(dim(X), dim(Xr)) && max(abs(X - Xr)) == 0, "\n")
}
ref <- read.csv("data/mit/reference_dates.csv", stringsAsFactors = FALSE); ref$date <- as.Date(ref$date)
rows <- list(); summ <- list()
for (meth in c("HLLH_first", "HLLH", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP")) {
  set.seed(2026)
  tt <- system.time(est <- tryCatch(sort(round(to_paper_convention(get_method(meth)(X), meth, offsets))),
                                    error = function(e) { cat(meth, "error:", conditionMessage(e), "\n"); NA }))[["elapsed"]]
  if (anyNA(est)) {                # if a method fails, record the failure and continue (as in realdata_eeg.R)
    summ[[meth]] <- data.frame(method = meth, n = n, p = ncol(X), K = NA, secs = tt,
                               median_days_to_reference = NA, n_within_7_days = NA)
    next
  }
  est <- est[est >= 1 & est <= n]
  dist <- vapply(est, function(e) min(abs(as.numeric(dates[e] - ref$date))), 0)
  near <- vapply(est, function(e) ref$event[which.min(abs(as.numeric(dates[e] - ref$date)))], "")
  cat(sprintf("%-10s (%6.1f s) K = %3d: %s\n", meth, tt, length(est),
              if (length(est) <= 12) paste(format(dates[est]), collapse = ", ") else "(more than 12)"))
  if (length(est)) rows[[meth]] <- data.frame(method = meth, index_1based = est, date = format(dates[est]),
                                              days_to_nearest_reference = dist, nearest_reference = near)
  summ[[meth]] <- data.frame(method = meth, n = n, p = ncol(X), K = length(est), secs = tt,
                             median_days_to_reference = if (length(est)) median(dist) else NA,
                             n_within_7_days = sum(dist <= 7))
}
write.csv(do.call(rbind, rows), "results_R/realdata_mit.csv", row.names = FALSE)
write.csv(do.call(rbind, summ), "results_R/realdata_mit_summary.csv", row.names = FALSE)
print(do.call(rbind, summ))
