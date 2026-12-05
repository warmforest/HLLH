# EEG features for the change point analysis (translation of python/features.py; base R only).
# EDF files are read directly (16-bit little-endian data records, physical units from the header).
# Per 1-s window and channel: log10(mean power + 1) of the Hann-windowed periodogram in the bands
# 1-4, 4-8, 8-13, 13-30 and 30-55 Hz (55 Hz excludes the 60 Hz line frequency).  Channels 19
# (P7-T7, the negative of T7-P7) and 23 (a second copy of T8-P8) are removed: 21 channels, p = 105.
read_edf <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  hdr <- readBin(con, "raw", 256)
  txt <- function(r) trimws(rawToChar(r))
  nrec <- as.integer(txt(hdr[237:244])); dur <- as.numeric(txt(hdr[245:252])); ns <- as.integer(txt(hdr[253:256]))
  h <- readBin(con, "raw", 256 * ns)
  pos <- 0
  fld <- function(w) { v <- vapply(seq_len(ns), function(i) txt(h[pos + (i - 1) * w + 1:w]), ""); pos <<- pos + w * ns; v }
  labels <- fld(16); fld(80); unit <- fld(8)
  pmin <- as.numeric(fld(8)); pmax <- as.numeric(fld(8)); dmin <- as.numeric(fld(8)); dmax <- as.numeric(fld(8))
  fld(80); nsamp <- as.integer(fld(8))
  spr <- sum(nsamp)
  d <- readBin(con, "integer", n = nrec * spr, size = 2, signed = TRUE, endian = "little")
  d <- matrix(d, nrow = spr)                                  # one column per data record
  off <- c(0, cumsum(nsamp))
  S <- lapply(seq_len(ns), function(k) {
    x <- as.numeric(d[(off[k] + 1):off[k + 1], , drop = FALSE])   # record after record
    pmin[k] + (x - dmin[k]) * (pmax[k] - pmin[k]) / (dmax[k] - dmin[k])
  })
  list(labels = labels, signals = S, fs = nsamp[1] / dur, unit = unit)
}

EEG_BANDS <- list(c(1, 4), c(4, 8), c(8, 13), c(13, 30), c(30, 55))
EEG_DROP <- c(19, 23)

eeg_features <- function(path, win = 1) {
  e <- read_edf(path)
  keep <- setdiff(seq_along(e$signals), EEG_DROP)
  m <- as.integer(round(win * e$fs)); n <- length(e$signals[[1]]) %/% m
  h <- 0.5 - 0.5 * cos(2 * pi * (0:(m - 1)) / m)
  f <- (0:(m - 1)) * e$fs / m
  cols <- list(); nm <- character(0)
  for (k in keep) {
    W <- matrix(e$signals[[k]][1:(n * m)], nrow = m)            # one column per window
    W <- W - rep(colMeans(W), each = m)
    P <- Mod(mvfft(W * h))^2
    for (b in EEG_BANDS) {
      sel <- f >= b[1] & f < b[2]
      cols[[length(cols) + 1]] <- log10(colMeans(P[sel, , drop = FALSE]) + 1)
      nm <- c(nm, sprintf("%s|%g-%gHz", e$labels[k], b[1], b[2]))
    }
  }
  X <- do.call(cbind, cols); colnames(X) <- nm
  X
}
