# Checks that R/toy_example.R reproduces the results reported in the paper
# (results/motivating_example/reference) exactly: the single realization of
# Table 1 and the per-realization estimates of all six methods over the 200 realizations of Table S1.
ref <- "results/motivating_example/reference"
ok <- TRUE
a <- read.csv("results_R/toy_example.csv", stringsAsFactors = FALSE, colClasses = "character")
b <- read.csv(file.path(ref, "toy_example.csv"), stringsAsFactors = FALSE, colClasses = "character")
if (!identical(a, b)) { ok <- FALSE; cat("Table 1: DIFFERENT\n"); print(a); print(b) } else cat("Table 1: identical\n")
xa <- read.csv("results_R/toy_example_data.csv"); xb <- read.csv(file.path(ref, "toy_example_data.csv"))
if (!identical(unname(as.matrix(xa)), unname(as.matrix(xb)))) { ok <- FALSE; cat("Table 1 data: DIFFERENT\n") } else cat("Table 1 data: identical\n")
e <- read.csv("results_R/toy_example_estimates.csv", stringsAsFactors = FALSE, colClasses = "character")
r <- read.csv(file.path(ref, "toy_example_estimates.csv"), stringsAsFactors = FALSE, colClasses = "character")
key <- function(d) paste(d$method, d$rep, d$est)
d1 <- setdiff(key(e), key(r)); d2 <- setdiff(key(r), key(e))
if (nrow(e) != nrow(r) || length(d1) || length(d2)) {
  ok <- FALSE; cat("Estimates: DIFFERENT in", max(length(d1), length(d2)), "rows\n"); print(head(d1)); print(head(d2))
} else cat("Estimates: identical (", nrow(e), "rows )\n")
cat(if (ok) "TOY EXAMPLE REPRODUCED\n" else "TOY EXAMPLE NOT REPRODUCED\n")
