# Optional native R export. Run: Rscript export_rds.R [folder]
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) >= 1L) {
  root <- normalizePath(arguments[[1L]])
} else {
  script_flag <- grep("^--file=", commandArgs(), value = TRUE)
  root <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[[1L]]))) else getwd()
}
source(file.path(root, "load_example.R"))
payload <- list(A = A, X = X, dates = dates, node_ids = node_ids, day_offsets = day_offsets)
path <- file.path(root, "processed", "mit_daily.rds")
saveRDS(payload, path, version = 3, compress = "xz")
stopifnot(identical(payload, readRDS(path)))
cat("Saved and round-trip verified:", path, "\n")
