# Run one method (HLLH or a competing method) on one group of designs.
# Usage:
#   Rscript R/run_competitors.R --group grid --method ECP --reps 200 --cores 32 \
#           [--p 1000] [--n 250] [--dep G-iid,G-ar] [--out results_R/grid_ECP.csv]
# groups : null, calibrated, original, grid, hetero, crossdep, new, new5000, alpha, sens,
#          size, garch (designs_list.R)
# methods: HLLH, HLLH_first, HLLH:<parameters> (see make_hllh in methods.R), ECP, SBS, INSPECT,
#          GEOCMP, ESAC, ESAC_oracle (methods.R)
# Reproducibility: replicate r of a setting uses set.seed(<code of the setting> * 1000 + r); the
# code depends only on the setting (not on the group named on the command line, the method or
# the number of cores), so every method is applied to exactly the same data sets.
# The output file is rewritten after every setting; settings already present are skipped, so an
# interrupted run can simply be restarted with the same command.
suppressPackageStartupMessages(library(parallel))
source("R/gen_designs.R"); source("R/designs_list.R"); source("R/metrics.R"); source("R/methods.R")

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(key, default = NULL) {
  i <- match(paste0("--", key), args)
  if (is.na(i)) default else args[i + 1]
}
group <- getarg("group"); method <- getarg("method")
reps <- as.integer(getarg("reps", "100")); cores <- as.integer(getarg("cores", "1"))
pf <- getarg("p"); nf <- getarg("n"); depf <- getarg("dep")
out <- getarg("out", sprintf("results_R/%s_%s.csv", group, gsub("[^A-Za-z0-9._-]", "_", method)))
offsets <- read.csv("results_R/offsets.csv", stringsAsFactors = FALSE)
fun <- get_method(method)

rbind_fill <- function(a, b) {
  cols <- union(names(a), names(b))
  for (cc in setdiff(cols, names(a))) a[[cc]] <- NA
  for (cc in setdiff(cols, names(b))) b[[cc]] <- NA
  rbind(a[cols], b[cols])
}
tag_int <- function(s) { v <- utf8ToInt(s); sum(v * seq_along(v)) %% 100000L }
done <- if (file.exists(out)) read.csv(out, stringsAsFactors = FALSE, check.names = FALSE) else NULL
key_of <- function(st) paste(st$group, st$study, st$dep, st$case, st$n, st$p)

for (st in designs_list(group)) {
  if (!is.null(pf) && st$p != as.numeric(pf)) next
  if (!is.null(nf) && st$n != as.numeric(nf)) next
  if (!is.null(depf) && !st$dep %in% strsplit(depf, ",")[[1]]) next
  if (!is.null(done) && key_of(st) %in% paste(done$group, done$study, done$noise, done$case, done$n, done$p)) next
  a <- alpha_n(st$n); tol <- a %/% 2
  seed0 <- tag_int(paste(st$group, st$study, st$dep, st$case, st$n, st$p)) * 1000L
  t0 <- Sys.time()
  one <- function(r) {
    set.seed(seed0 + r)
    d <- gen_any(st)
    if (grepl("oracle", method) && is.null(d$tau)) return(list(fail = TRUE, msg = "no tau for this design", secs = 0))
    tt <- system.time(raw <- tryCatch(fun(d$X, d$tau), error = function(e) structure(conditionMessage(e), class = "err")))[["elapsed"]]
    if (inherits(raw, "err")) return(list(fail = TRUE, msg = as.character(raw), secs = tt))
    est <- to_paper_convention(raw, method, offsets)
    c(evaluate_one(st$n, d$cps, est, tol), list(fail = FALSE, secs = tt))
  }
  res <- mclapply(seq_len(reps), one, mc.cores = cores, mc.preschedule = FALSE)
  ok <- Filter(function(x) is.list(x) && !isTRUE(x$fail), res)
  nfail <- reps - length(ok)
  if (nfail > 0) {
    msgs <- unique(unlist(lapply(Filter(function(x) is.list(x) && isTRUE(x$fail), res), `[[`, "msg")))
    message(sprintf("  %d failures: %s", nfail, paste(head(msgs, 3), collapse = " | ")))
  }
  if (length(ok) == 0) next
  row <- summarize_setting(st, method, ok, a, tol, vapply(ok, `[[`, numeric(1), "secs"))
  row$n_fail <- nfail
  done <- if (is.null(done)) row else rbind_fill(done, row)
  write.csv(done, out, row.names = FALSE)
  cat(sprintf("[%s] %s %s n=%d p=%d %s: meanK=%.3f%s  (%.1f s/rep, %.1f min)\n",
              method, group, st$dep, st$n, st$p, st$case, row$mean_Khat,
              if (!is.null(row$det_mean)) sprintf(" det=%.2f spur=%.2f", row$det_mean, row$spurious_per_rep) else "",
              row$sec_per_rep, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
