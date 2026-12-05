# Compare results_R/gen_check_R.csv with results_R/gen_check_py.csv (see R/check_generators.R).
# The AR/MA coefficients and hence the jumps tau_l are random in every replicate, so single
# components are noisy; the acceptance check is made on averages over the components of each
# Part (components 1-10, 11-20, 21-30 for p = 30) within each design and segment.
a <- read.csv("results_R/gen_check_R.csv"); b <- read.csv("results_R/gen_check_py.csv")
m <- merge(a, b, by = c("design", "segment", "component"), suffixes = c(".R", ".py"))
m$part <- cut(m$component, c(0, 10, 20, 30), labels = c("P1", "P2", "P3"))
g <- aggregate(cbind(mean.R, mean.py, var.R, var.py) ~ design + segment + part, m, mean)
g$dmean <- abs(g$mean.R - g$mean.py); g$rvar <- g$var.R / g$var.py
g$ok <- g$dmean < 0.05 * sqrt(g$var.py) + 0.02 & g$rvar > 0.93 & g$rvar < 1.07
print(g[order(g$ok, g$design, g$segment, g$part), ], digits = 3)
cat(sprintf("\nrows outside tolerance: %d of %d (acceptance: |mean diff| < 0.05 sd + 0.02, variance ratio in (0.93, 1.07))\n",
            sum(!g$ok), nrow(g)))
