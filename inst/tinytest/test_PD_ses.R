library(Matrix)
data(africa)
x <- africa$comm[1:60, ]
x <- x[, colSums(x) > 0]
p <- africa$phylo

# observed PD and output shape
set.seed(1)
r <- PD_ses(x, p, "r0", reps = 49)
expect_equal(unname(r$pd_obs), unname(PD(x, p)))
expect_equal(nrow(r), nrow(x))
expect_true(all(c("ID", "pd_obs.z", "pd_pvalue", "signif") %in% names(r)))
expect_true(all(r$pd_obs_c_upper + r$pd_obs_c_lower <= 49))

# old model names map to vegan methods
set.seed(2); a <- PD_ses(x, p, "tipshuffle", reps = 19)
set.seed(2); b <- PD_ses(x, p, "r0", reps = 19)
expect_equal(a, b)

# dense input gives the same result as sparse
set.seed(3); a <- PD_ses(as.matrix(x), p, "c0", reps = 19)
set.seed(3); b <- PD_ses(x, p, "c0", reps = 19)
expect_equal(a, b)

# c0 and r00 share one null across sites
r <- PD_ses(x, p, "c0", reps = 49)
expect_equal(length(unique(round(r$pd_rand.mean, 8))), 1)

# r0 keeps richness: richer sites have larger null PD
s <- rowSums(x > 0)
r <- PD_ses(x, p, "r0", reps = 199)
expect_true(all(r$pd_rand.mean[s == max(s)] > r$pd_rand.mean[s == min(s)]))

# exact routes agree with vegan simulation
for (m in c("r00", "r0", "r1", "r2", "c0")) {
  set.seed(4); f <- PD_ses(x, p, m, reps = 199)
  set.seed(5); v <- PD_ses(x, p, m, reps = 199, fast = FALSE)
  expect_true(median(abs(f$pd_rand.mean - v$pd_rand.mean) / v$pd_rand.mean) < 0.02, info = m)
}

# sequential models run with thinning
r <- PD_ses(x, p, "curveball", reps = 19, burnin = 100, thin = 10)
expect_equal(nrow(r), nrow(x))
expect_true(all(is.finite(r$pd_rand.mean)))
