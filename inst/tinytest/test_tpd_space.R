library(phyloregion)

## trait space -----------------------------------------------------------------
set.seed(3)
n <- 60
tr <- data.frame(species = paste0("sp", 1:n), a = rnorm(n), b = rnorm(n),
                 g = sample(c("x", "y"), n, TRUE))
s <- suppressMessages(tpd_space(tr, bins = 60))
expect_inherits(s, "tpd_space")
expect_equal(dim(s$scores), c(n, 2))
expect_equal(sum(s$density), 1, tolerance = 1e-10)        # one bucket of sand in total
expect_equal(sum(s$variance), 1, tolerance = 1e-10)
expect_true(s$occupied[["99%"]] > s$occupied[["50%"]])
expect_true(all(c("a", "b", "g:x", "g:y") %in% rownames(s$loadings)))

## a subset is drawn in the same space and is again one bucket
D <- phyloregion:::.space_density(s, paste0("sp", 1:10))
expect_equal(dim(D), dim(s$density))
expect_equal(sum(D), 1, tolerance = 1e-10)
expect_error(phyloregion:::.space_density(s, "sp1"))

## density quantiles: 0 at the peak, 1 where there is no density
q <- phyloregion:::.space_quantile(matrix(c(0.5, 0.3, 0.2, 0), 2))
expect_equal(as.vector(q), c(0.5, 0.8, 1, 1))

## a single normal kernel: the 50% and 99% areas match theory (pi r^2)
m <- seq(-6, 6, length.out = 401); h <- (m[2] - m[1])^2
G <- outer(dnorm(m), dnorm(m)) * h
qg <- phyloregion:::.space_quantile(G / sum(G))
expect_equal(sum(qg <= 0.5) * h, pi * -2 * log(0.5), tolerance = 0.02)
expect_equal(sum(qg <= 0.99) * h, pi * -2 * log(0.01), tolerance = 0.02)

expect_error(suppressMessages(tpd_space(tr[1:2, ])))       # too few species
expect_error(suppressMessages(tpd_space(tr[, c("species", "a")])))   # one axis only

## plots run
pdf(NULL)
expect_silent(plot(s))
expect_silent(plot(s, species = paste0("sp", 1:20), points = TRUE, arrows = FALSE))
dev.off()

## response ---------------------------------------------------------------------
if (requireNamespace("mgcv", quietly = TRUE)) {
  set.seed(4)
  y <- setNames(rbinom(n, 1, plogis(3 * s$scores[, 1])), rownames(s$scores))
  r <- tpd_response(s, y)
  expect_inherits(r, "tpd_response")
  expect_equal(dim(r$prediction), dim(s$density))
  expect_equal(r$mean, mean(y))
  expect_true(r$p.value < 0.05)
  expect_true(mean(r$prediction[s$mids[[1]] > 1, ]) > mean(r$prediction[s$mids[[1]] < -1, ]))
  yy <- y; yy[1:5] <- NA
  expect_equal(tpd_response(s, yy)$n, n - 5)
  expect_error(tpd_response(s, unname(y)))
  pdf(NULL); expect_silent(plot(r)); dev.off()
}
