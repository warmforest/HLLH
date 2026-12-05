# Setting lists of the simulation designs, by group (null, calibrated, original, grid, hetero, ...).  Each element is a list with group, study, dep, case, n, p, s, m.

designs_list <- function(group) {
  out <- list()
  add <- function(...) out[[length(out) + 1]] <<- list(...)
  if (group == "null") {
    for (p in c(100, 1000, 5000)) for (n in c(250, 500)) for (dep in c("iid", "ar1", "ma1"))
      add(group = "null", study = "null", dep = dep, case = "-", n = n, p = p, s = NA, m = NA)
  } else if (group == "calibrated") {
    for (p in c(100, 1000, 5000)) for (n in c(250, 500)) {
      for (m in c(1, 2, 4)) add(group = "calibrated", study = "S1", dep = "iid", case = paste0("x", m), n = n, p = p, s = NA, m = m)
      for (dep in c("ar1", "ma1")) for (m in c(2, 4))
        add(group = "calibrated", study = "S1dep", dep = dep, case = paste0("x", m), n = n, p = p, s = NA, m = m)
    }
  } else if (group == "original") {
    for (p in c(100, 1000, 5000)) for (n in c(250, 500)) {
      add(group = "original", study = "S1", dep = "iid", case = "-", n = n, p = p, s = NA, m = NA)
      for (dep in c("iid", "ar1", "ma1")) for (case in c("sparse", "dense"))
        add(group = "original", study = "S2", dep = dep, case = case, n = n, p = p, s = NA, m = NA)
      for (case in c("sparse", "dense"))
        add(group = "original", study = "S3", dep = "iid", case = case, n = n, p = p, s = NA, m = NA)
    }
  } else if (group == "grid") {
    for (n in c(250, 500)) for (s in c(2, 5, 20, 100, 333)) for (m in c(0.5, 1, 1.5, 2, 3))
      add(group = "grid", study = "grid", dep = "iid", case = sprintf("s%dm%g", s, m), n = n, p = 1000, s = s, m = m)
  } else if (group == "hetero") {
    for (n in c(250, 500)) for (dep in c("iid", "ar1")) {
      add(group = "hetero", study = "hetero", dep = dep, case = "null", n = n, p = 1000, s = 0, m = 0)
      for (s in c(5, 20, 100)) for (m in c(1, 2, 3))
        add(group = "hetero", study = "hetero", dep = dep, case = sprintf("s%dm%g", s, m), n = n, p = 1000, s = s, m = m)
    }
  } else if (group == "crossdep") {
    for (n in c(250, 500)) for (kind in c("toep0.5", "toep0.9", "equi0.3", "factor3")) for (m in c(0, 1, 2))
      add(group = "crossdep", study = "crossdep", dep = kind, case = paste0("m", m), n = n, p = 1000, s = NA, m = m)
  } else if (group %in% c("new", "new5000")) {
    # Section 6 (python/designs_sec6.py): blocks E1-E4, E6 x n x (s, m); E5 transient changes.
    blocks <- list(E1 = "G-iid", E2 = c("t5", "t3"), E3 = "G-ar", E4 = c("equi0.3", "factor3"), E6 = "mixed-ar")
    if (group == "new5000") blocks <- list(E6 = "mixed-ar")
    pp <- if (group == "new") 1000 else 5000
    cfg <- list(c(0, 0), c(5, 2), c(50, 1.5), c(333, 0.5))
    for (b in names(blocks)) for (noise in blocks[[b]]) for (n in c(250, 500)) for (sm in cfg)
      add(group = group, study = b, dep = noise, case = sprintf("s%gm%g", sm[1], sm[2]), n = n, p = pp, s = sm[1], m = sm[2])
    if (group == "new") {
      bumps <- list(list("bump-iidG", 5, 2), list("bump-iidG", 50, 1), list("bump-iidG", 50, 1.5),
                    list("bump-arG", 5, 2), list("bump-arG", 50, 1.5))
      for (bb in bumps)
        add(group = group, study = "E5", dep = bb[[1]], case = sprintf("s%gm%g", bb[[2]], bb[[3]]), n = 700, p = 1000, s = bb[[2]], m = bb[[3]])
    }
  } else if (group == "alpha") {
    # Sensitivity to alpha_n: the E1 and E3 settings of group "new" (same data sets).
    for (b in list(c("E1", "G-iid"), c("E3", "G-ar"))) for (n in c(250, 500))
      for (sm in list(c(0, 0), c(5, 2), c(50, 1.5), c(333, 0.5)))
        add(group = "new", study = b[1], dep = b[2], case = sprintf("s%gm%g", sm[1], sm[2]), n = n, p = 1000, s = sm[1], m = sm[2])
  } else if (group == "sens") {
    # Sensitivity to the other tuning parameters (n = 250, p = 1000); settings of other groups.
    add(group = "null", study = "null", dep = "iid", case = "-", n = 250, p = 1000, s = NA, m = NA)
    add(group = "null", study = "null", dep = "ar1", case = "-", n = 250, p = 1000, s = NA, m = NA)
    add(group = "crossdep", study = "crossdep", dep = "equi0.3", case = "m0", n = 250, p = 1000, s = NA, m = 0)
    add(group = "original", study = "S2", dep = "iid", case = "dense", n = 250, p = 1000, s = NA, m = NA)
    add(group = "calibrated", study = "S1", dep = "iid", case = "x1", n = 250, p = 1000, s = NA, m = 1)
  } else if (group == "size") {
    # False detections under no change: first pass, plain second pass, default (p = 1000).
    for (n in c(250, 500)) {
      for (dep in c("iid", "ar1", "ma1")) add(group = "null", study = "null", dep = dep, case = "-", n = n, p = 1000, s = NA, m = NA)
      for (kind in c("toep0.5", "toep0.9", "equi0.3", "factor3"))
        add(group = "crossdep", study = "crossdep", dep = kind, case = "m0", n = n, p = 1000, s = NA, m = 0)
      add(group = "new", study = "E2", dep = "t3", case = "s0m0", n = n, p = 1000, s = 0, m = 0)
      for (dep in c("iid", "ar1")) add(group = "hetero", study = "hetero", dep = dep, case = "null", n = n, p = 1000, s = 0, m = 0)
    }
  } else if (group == "garch") {
    # Volatility clustering and long memory (n = 500, p = 1000); the other rows of that table
    # come from groups "new", "null" and "original".
    for (nz in c("garch-ind", "garch-common", "arfima0.3"))
      add(group = "garch", study = "G5", dep = nz, case = "s0m0", n = 500, p = 1000, s = 0, m = 0)
    add(group = "garch", study = "G5", dep = "garch-common", case = "s50m1", n = 500, p = 1000, s = 50, m = 1)
  } else stop("unknown group ", group)
  out
}

alpha_n <- function(n) floor(0.7 * sqrt(n * log(n)))
