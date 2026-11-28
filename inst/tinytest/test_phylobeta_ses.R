library(Matrix)
data(africa)
x <- africa$comm[1:40, ]
x <- x[, colSums(x) > 0]
p <- africa$phylo
p <- ape::keep.tip(p, intersect(p$tip.label, colnames(x)))
x <- x[, p$tip.label]

# observed values match phylobeta()
pb <- phylobeta(x, p)
expect_equal(as.vector(phylobeta_ses(x, p, "simpson", reps = 2)$phylobeta_obs), as.vector(pb[[1]]))
expect_equal(as.vector(phylobeta_ses(x, p, "sorensen", reps = 2)$phylobeta_obs), as.vector(pb[[3]]))
expect_equal(as.vector(phylobeta_ses(x, p, "jaccard", reps = 2)$phylobeta_obs),
             as.vector(phylobeta(x, p, "jaccard")[[3]]))

# output: dist objects with site labels
set.seed(1)
r <- phylobeta_ses(x, p, reps = 49)
expect_inherits(r$phylobeta_obs_z, "dist")
expect_equal(attr(r$phylobeta_obs_z, "Labels"), rownames(x))
expect_equal(r$reps, 49)
expect_true(all(r$phylobeta_pvalue > 0 & r$phylobeta_pvalue <= 1, na.rm = TRUE))

# old model names and dense input
set.seed(2); a <- phylobeta_ses(x, p, model = "colwise", reps = 9)
set.seed(2); b <- phylobeta_ses(as.matrix(x), p, model = "tipshuffle", reps = 9)
expect_equal(a, b)

# null mean matches a slow reference (tip labels shuffled, phylobeta recomputed)
set.seed(3); r <- phylobeta_ses(x, p, "sorensen", reps = 199)
set.seed(4); ref <- rowMeans(sapply(1:199, function(i) {
  q <- p; q$tip.label <- sample(q$tip.label)
  as.vector(phylobeta(x[, q$tip.label], q)[[3]]) }))
expect_true(cor(as.vector(r$phylobeta_rand_mean), ref) > 0.99)

# vegan null models run, sequential ones with thinning
for (m in c("r0", "c0", "curveball")) {
  r <- phylobeta_ses(x, p, model = m, reps = 9, burnin = 50, thin = 5)
  expect_equal(length(r$phylobeta_obs_z), choose(nrow(x), 2), info = m)
}
