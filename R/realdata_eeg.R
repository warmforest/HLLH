# CHB-MIT scalp EEG, patient chb01 (the 7 recordings with an annotated seizure): HLLH and the
# competing methods on log band-power features (R/eeg_features.R; n = 3600 one-second windows per
# one-hour recording, p = 105).  Every seizure gives two change points with known locations: the
# annotated onset and offset.  Window k covers seconds [k-1, k) of the recording, so a seizure
# starting at second s gives the change point k = s + 1 (first window of the new segment).
# alpha_n: the default rule gives 120 windows, longer than every seizure (27-101 s), so that onset and
# offset could not be separated; alpha_n = 10 is used instead, less than half the duration of the
# shortest seizure (27 s), as Sections 6.2 and 7.2 describe.  All other settings are the defaults.
# Evaluation (fixed in advance): an onset/offset is detected if an estimate lies within 10 windows
# (10 s); other estimates are counted per hour of recording.
# Output: results_R/realdata_eeg.csv (estimates), results_R/realdata_eeg_events.csv (per seizure),
#         results_R/realdata_eeg_summary.csv, results_R/eeg_features_check.txt
source("R/methods.R"); source("R/eeg_features.R")
offsets <- read.csv("results_R/offsets.csv", stringsAsFactors = FALSE)
sz <- read.csv("data/eeg/seizures.csv", stringsAsFactors = FALSE)
METH <- c("HLLH_first:alpha=10", "HLLH:alpha=10", "ESAC", "INSPECT", "SBS", "GEOCMP", "ECP")
TOL <- 10
rows <- list(); ev <- list()
for (i in seq_len(nrow(sz))) {
  f <- sz$file[i]; X <- eeg_features(file.path("data/eeg", f)); n <- nrow(X)
  if (f == "chb01_03.edf" && file.exists("verify/eeg_features_chb01_03.csv")) {
    Xp <- as.matrix(read.csv("verify/eeg_features_chb01_03.csv", header = FALSE))
    msg <- sprintf("R features vs Python features (chb01_03): dims %s, max abs diff %.3g, max rel diff %.3g",
                   paste(dim(X), collapse = "x"), max(abs(X - Xp)), max(abs(X - Xp) / pmax(abs(Xp), 1)))
    cat(msg, "\n"); writeLines(msg, "results_R/eeg_features_check.txt")
  }
  on <- sz$onset_seconds[i] + 1; off <- sz$offset_seconds[i] + 1
  for (meth in METH) {
    set.seed(2026)
    tt <- system.time(est <- tryCatch(sort(round(to_paper_convention(get_method(meth)(X), meth, offsets))),
                                      error = function(e) { cat(meth, f, "error:", conditionMessage(e), "\n"); NA }))[["elapsed"]]
    if (anyNA(est)) next
    est <- est[est >= 1 & est <= n]
    e_on <- if (length(est)) min(abs(est - on)) else NA; e_off <- if (length(est)) min(abs(est - off)) else NA
    other <- sum(abs(est - on) > TOL & abs(est - off) > TOL)
    ev[[length(ev) + 1]] <- data.frame(file = f, method = meth, n = n, onset = on, offset = off, K = length(est),
      onset_detected = isTRUE(e_on <= TOL), onset_error = e_on, offset_detected = isTRUE(e_off <= TOL),
      offset_error = e_off, other_estimates = other, secs = tt)
    if (length(est)) rows[[length(rows) + 1]] <- data.frame(file = f, method = meth, window_1based = est)
    cat(sprintf("%s %-20s (%6.1f s) K = %3d, onset %s, offset %s, other %d\n", f, meth, tt, length(est),
                if (isTRUE(e_on <= TOL)) paste0("found (", e_on, ")") else "missed",
                if (isTRUE(e_off <= TOL)) paste0("found (", e_off, ")") else "missed", other))
  }
}
E <- do.call(rbind, ev)
write.csv(do.call(rbind, rows), "results_R/realdata_eeg.csv", row.names = FALSE)
write.csv(E, "results_R/realdata_eeg_events.csv", row.names = FALSE)
S <- do.call(rbind, lapply(split(E, E$method), function(x) data.frame(method = x$method[1],
  onsets_detected = sum(x$onset_detected), offsets_detected = sum(x$offset_detected), seizures = nrow(x),
  median_onset_error = median(x$onset_error[x$onset_detected]), other_per_hour = sum(x$other_estimates) / (sum(x$n) / 3600),
  total_secs = sum(x$secs))))
write.csv(S, "results_R/realdata_eeg_summary.csv", row.names = FALSE)
print(S)
