# Run: Rscript load_example.R [folder]
# Uses base R only. If sourcing interactively, run from this folder.
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) >= 1L) {
  root <- normalizePath(arguments[[1L]])
} else {
  script_flag <- grep("^--file=", commandArgs(), value = TRUE)
  root <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[[1L]]))) else getwd()
}
date_index <- read.csv(file.path(root, "processed", "date_index.csv"), stringsAsFactors = FALSE)
node_index <- read.csv(file.path(root, "processed", "node_index.csv"),
                       colClasses = c("integer", "integer", "character"))
connection <- gzfile(file.path(root, "processed", "daily_edges.csv.gz"), "rt")
edges <- read.csv(connection)
close(connection)
dates <- as.Date(date_index$date)
node_ids <- node_index$original_node_id
day_offsets <- date_index$days_since_start
A <- array(0L, dim = c(93L, 93L, 314L))  # A[i,j,t], R axes differ from NumPy.
location <- cbind(edges$node_i_0based + 1L, edges$node_j_0based + 1L,
                  edges$time_index_0based + 1L)
A[location] <- 1L
A[location[, c(2L, 1L, 3L), drop = FALSE]] <- 1L
X <- matrix(A, nrow = 93L * 93L, ncol = 314L)  # Column-major vec, as in NPZ.
stopifnot(identical(dim(A), c(93L, 93L, 314L)),
          identical(dim(X), c(8649L, 314L)),
          length(dates) == 314L, all(diff(dates) > 0),
          all(vapply(seq_len(314L), function(t) all(diag(A[,,t]) == 0L), logical(1))),
          all(vapply(seq_len(314L), function(t) identical(A[,,t], t(A[,,t])), logical(1))),
          identical(as.integer(colSums(X) / 2L), as.integer(date_index$undirected_edges)))
# A detected one-based index k maps to dates[k], not start_date + k - 1.
# Optional native R output:
# saveRDS(list(A=A, X=X, dates=dates, node_ids=node_ids, day_offsets=day_offsets), "mit_daily.rds")
cat("A:", dim(A), " X:", dim(X), " dates:", as.character(dates[1]), "to",
    as.character(tail(dates, 1)), "\n")
