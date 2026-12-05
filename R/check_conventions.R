# Determine, for every method, how its reported locations relate to the paper's
# convention (first index of the new segment).  A single large mean shift is placed so that the
# new segment starts at z = 101; offset = 101 - (reported location closest to 101).
# Writes results_R/offsets.csv.  HLLH returns 1-based positions and is not shifted; its measured offset is
# close to 0 (its estimates are averages over components).  Usage: Rscript R/check_conventions.R
source("R/methods.R")
set.seed(1)
n <- 200; p <- 20; z <- 101
rows <- list()
for (meth in c("HLLH", "ECP", "SBS", "INSPECT", "GEOCMP", "KCPA", "ESAC")) {
  offs <- c()
  for (r in 1:5) {
    X <- matrix(rnorm(n * p), n, p)
    X[z:n, ] <- X[z:n, ] + 3
    raw <- tryCatch(get_method(meth)(X), error = function(e) { message(meth, ": ", conditionMessage(e)); NULL })
    if (length(raw) == 0) next
    offs <- c(offs, z - raw[which.min(abs(raw - z))])
  }
  tab <- sort(table(offs), decreasing = TRUE)
  off <- if (length(tab)) as.numeric(names(tab)[1]) else NA
  cat(sprintf("%-13s offsets over 5 runs: %s  -> offset = %s\n", meth, paste(offs, collapse = " "), off))
  rows[[length(rows) + 1]] <- data.frame(method = meth, offset = off, all = paste(offs, collapse = " "))
}
# The oracle-scaled variant of ESAC calls the same package function, so it shares the offset.
tab <- do.call(rbind, rows)
for (pr in list(c("ESAC_oracle", "ESAC")))
  rows[[length(rows) + 1]] <- data.frame(method = pr[1], offset = tab$offset[tab$method == pr[2]], all = paste("same as", pr[2]))
dir.create("results_R", showWarnings = FALSE)
write.csv(do.call(rbind, rows), "results_R/offsets.csv", row.names = FALSE)
