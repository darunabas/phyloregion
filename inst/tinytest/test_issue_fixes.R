## regression tests for GitHub issues #9, #14, #16, #18, #22

library(phyloregion)
library(ape)
library(Matrix)

tree <- read.tree(text ="((t1:1,t2:1)N2:1,(t3:1,t4:1)N3:1)N1;")
com <- matrix(c(1,0,1,1,0,0,
                1,0,0,1,1,0,
                1,1,1,1,1,1,
                0,0,1,1,0,1), 6, 4,
              dimnames=list(paste0("g",1:6), tree$tip.label))
com_sparse <- Matrix(com, sparse=TRUE)
pe <- phylo_endemism(com_sparse, tree)

## #22 phylo_endemism with data.frame, matrix and unnamed sparse input
df <- data.frame(com, check.names = FALSE)
expect_equal(phylo_endemism(df, tree), pe)
expect_equal(phylo_endemism(com, tree), pe)
df_id <- data.frame(site = rownames(com), com, row.names = NULL)
expect_equal(phylo_endemism(df_id, tree), pe)
nonames <- com_sparse
rownames(nonames) <- NULL
expect_equal(phylo_endemism(nonames, tree), unname(pe))

## #9 dense2sparse with an id column, informative label error
expect_equal(dense2sparse(df_id), com_sparse)
com5 <- cbind(com, t5 = 1)
expect_error(phylobeta(Matrix(com5, sparse = TRUE), tree), "t5")

## #14 mean_dist with matrices, files and differing labels
d <- lapply(1:3, function(i) dist(matrix(i * (1:10), 5,
            dimnames = list(letters[1:5], NULL))))
md <- mean_dist(d, trace = 0)
expect_equal(as.matrix(md), as.matrix(d[[2]]))
expect_equal(mean_dist(lapply(d, as.matrix), trace = 0), md)
f <- file.path(tempdir(), paste0("mat", 1:3, ".csv"))
for (i in 1:3) write.csv(as.matrix(d[[i]]), f[i])
expect_equal(mean_dist(f, trace = 0), md)
d2 <- c(d[1:2], list(dist(matrix(1:4, 2, dimnames = list(c("a", "z"), NULL)))))
m2 <- as.matrix(mean_dist(d2, trace = 0))
expect_equal(dim(m2), c(6L, 6L))
expect_true(is.na(m2["b", "z"]))
expect_equal(m2["a", "z"], sqrt(2))

## #16, #18 clear errors in phyloregion()
pb <- phylobeta(com_sparse, tree)
expect_error(phyloregion(pb, k = 2), "dist object")
if (requireNamespace("terra", quietly = TRUE)) {
  p <- terra::vect(system.file("ex/sa.json", package = "phyloregion"))
  names(p) <- "id"
  expect_error(phyloregion(pb[[1]], k = 2, pol = p), "grids")
}
