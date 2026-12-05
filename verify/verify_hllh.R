# Check of the R port of HLLH (R/hllh.R) against the Python reference implementation.
# The reference outputs in verify/ were produced by python/make_reference.py; the R code is run on
# the same data with the same second-pass permutations.  Every quantity must agree:
#   scales (relative difference < 1e-8), component estimates of the first and of the liberal pass
#   (identical), residuals and AR coefficients (< 1e-8), resampled window counts and presence
#   (identical), change points of the first pass and of the full procedure (identical up to 1e-8).
# PASS* means that everything agrees except the resampled window counts W and presence P.  This
# happens for the MIT network (case 8): on 0/1 data many local maxima of the moving sum are exactly
# tied, and R and Python can break a tie differently in some resamples (floating-point summation
# order).  The scales, component estimates and both sets of change points are still identical.
# Usage (repository directory): Rscript verify/verify_hllh.R      -> results_R/verify_hllh.csv
source("R/hllh.R")
read_mat <- function(f) as.matrix(read.csv(f, header = FALSE))
read_long <- function(f, p) {
  d <- read.csv(f)
  lapply(seq_len(p), function(l) sort(d$est0[d$col == l]))
}
read_meta <- function(f) {
  txt <- paste(readLines(f, warn = FALSE), collapse = "")
  if (requireNamespace("jsonlite", quietly = TRUE)) return(jsonlite::fromJSON(txt))
  stop("package jsonlite is needed: install.packages('jsonlite')")
}
same_sets <- function(a, b) all(mapply(function(x, y) length(x) == length(y) && all(x == y), a, b))
cases <- read.csv("verify/cases.csv", stringsAsFactors = FALSE)
rows <- list()
for (k in cases$case) {
  pre <- sprintf("verify/case%d_", k)
  meta <- read_meta(paste0(pre, "meta.json"))
  X <- read_mat(paste0(pre, "X.csv")); p <- ncol(X)
  perms <- read_mat(paste0(pre, "perms.csv"))
  t0 <- Sys.time()
  r <- hllh(X, a = meta$a, kmax = meta$kmax, resid = meta$resid, perms = perms, debug = TRUE)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  sc_ref <- as.numeric(read_mat(paste0(pre, "sc.csv")))
  z1_ref <- as.numeric(meta$z1) + 1; full_ref <- as.numeric(meta$full) + 1
  chk <- c(
    scale_rel = max(abs(r$scale - sc_ref) / sc_ref),
    comp_same = as.numeric(same_sets(lapply(r$comp, as.numeric), read_long(paste0(pre, "comp.csv"), p))),
    lib_same = as.numeric(same_sets(lapply(r$lib, as.numeric), read_long(paste0(pre, "lib.csv"), p))),
    resid_abs = max(abs(r$R - read_mat(paste0(pre, "R.csv")))),
    phi_abs = if (meta$kmax > 0) max(abs(r$phi - read_mat(paste0(pre, "phi.csv")))) else 0,
    W_diff = sum(r$W != read_mat(paste0(pre, "W.csv"))),
    P_diff = sum(r$P != (read_mat(paste0(pre, "P.csv")) == 1)),
    first_same = as.numeric(length(r$first) == length(z1_ref) && all(abs(r$first - z1_ref) < 1e-8)),
    full_same = as.numeric(length(r$full) == length(full_ref) && all(abs(r$full - full_ref) < 1e-8)))
  core <- chk["scale_rel"] < 1e-8 && chk["comp_same"] == 1 && chk["lib_same"] == 1 && chk["resid_abs"] < 1e-8 &&
    chk["phi_abs"] < 1e-8 && chk["first_same"] == 1 && chk["full_same"] == 1
  strict <- core && chk["W_diff"] == 0 && chk["P_diff"] == 0
  pass <- core
  cat(sprintf("case %d %-20s %s  (%.1f s)  R: first = %s | full = %s ; Python: full = %s\n", k, meta$name,
              if (strict) "PASS" else if (core) "PASS*" else "FAIL", secs, paste(round(r$first, 3), collapse = " "),
              paste(round(r$full, 3), collapse = " "), paste(round(full_ref, 3), collapse = " ")))
  if (!strict) print(chk)
  rows[[length(rows) + 1]] <- data.frame(case = k, name = meta$name, pass = pass, strict = strict, secs = secs, t(chk))
}
res <- do.call(rbind, rows)
dir.create("results_R", showWarnings = FALSE)
write.csv(res, "results_R/verify_hllh.csv", row.names = FALSE)
if (all(res$pass) && !all(res$strict)) cat("\nPASS*: identical results; only resampled window counts differ (ties), see the header of this script")
cat(if (all(res$pass)) "\nALL CASES PASS\n" else "\nSOME CASES FAIL: see results_R/verify_hllh.csv\n")
quit(status = if (all(res$pass)) 0 else 1)
