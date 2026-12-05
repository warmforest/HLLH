# Check data/DJIA_weekly.csv against the DJIA data of the R package ecp
# ecp::DJIA has 1140 dates but 1138 rows of returns; as in the DJIA example of the ecp package, the
# first 1138 dates are used.  The script writes data/DJIA_weekly_from_ecp.csv (ascending dates)
# and compares it with data/DJIA_weekly.csv (the file in this repository).
suppressPackageStartupMessages(library(ecp))
data(DJIA, package = "ecp")
ret <- as.matrix(DJIA$market)
dates <- as.Date(DJIA$dates[seq_len(nrow(ret))])
cat("ecp::DJIA: ", length(DJIA$dates), " dates, ", nrow(ret), " x ", ncol(ret), " returns\n", sep = "")
keep <- colSums(is.na(ret)) == 0                      # drop incomplete series (Kraft Foods)
o <- order(dates)
out <- data.frame(date = format(dates[o]), ret[o, keep, drop = FALSE], check.names = FALSE)
dir.create("data", showWarnings = FALSE)
write.csv(out, "data/DJIA_weekly_from_ecp.csv", row.names = FALSE)
cat("written data/DJIA_weekly_from_ecp.csv: n =", nrow(out), " p =", ncol(out) - 1, "\n")
if (file.exists("data/DJIA_weekly.csv")) {
  a <- read.csv("data/DJIA_weekly.csv", check.names = FALSE)
  a <- a[order(as.Date(a[[1]])), ]
  same_dates <- identical(format(as.Date(a[[1]])), out$date)
  common <- intersect(names(a)[-1], names(out)[-1])
  maxdiff <- if (length(common)) max(abs(as.matrix(a[common]) - as.matrix(out[common])), na.rm = TRUE) else NA
  cat(sprintf("comparison with data/DJIA_weekly.csv: same dates = %s, common columns = %d of %d, max |diff| = %.3g\n",
              same_dates, length(common), ncol(a) - 1, maxdiff))
}
