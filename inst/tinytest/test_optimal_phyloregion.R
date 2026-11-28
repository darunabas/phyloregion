# explained variance matches a brute-force calculation on the full matrix
set.seed(1)
x <- matrix(rnorm(60 * 5, sd = 0.3), 60) + matrix(rnorm(4 * 5), 4)[sample(4, 60, TRUE), ]
d <- dist(x)
h <- hclust(d, "average")
r <- phyloregion:::css.hclust(d, h, k = 10)
D2 <- as.matrix(d)^2
wss <- function(cl) sum(vapply(unique(cl), function(z) {
  i <- cl == z
  sum(D2[i, i]) / 2 / sum(i)
}, 0))
tss <- sum(D2) / 2 / 60
ev <- vapply(1:10, function(k) 1 - wss(cutree(h, k)) / tss, 0)
expect_equal(r$ev, ev)
expect_equal(r$tss[1], tss)

# matrix and dist input agree, and k is capped at the number of sites
o <- optimal_phyloregion(d, k = 10)
expect_equal(optimal_phyloregion(as.matrix(d), k = 10)$df$ev, o$df$ev)
expect_equal(nrow(optimal_phyloregion(as.dist(as.matrix(d)[1:8, 1:8]), k = 20)$df), 8)
expect_true(o$optimal$k >= 1)
