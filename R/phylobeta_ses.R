rt <- function (phy) {
    phy$tip.label <- phy$tip.label[sample(length(phy$tip.label))]
    return(phy)
}

# pairwise phylogenetic dissimilarity of all sites, from shared and unique branch lengths
.beta_pairs <- function(x, P, index) {
  y <- x %*% P$M
  y@x[] <- 1
  pd <- as.vector(y %*% P$el)
  a <- as.matrix(tcrossprod(y %*% Diagonal(x = P$el), y))
  a <- a[lower.tri(a)]                                 # same order as dist
  m <- length(pd) - 1L
  b <- pd[rep(1:m, m:1)] - a
  c <- pd[sequence(m:1) + rep(1:m, m:1)] - a
  v <- switch(index, simpson = pmin(b, c) / (a + pmin(b, c)),
              sorensen = (b + c) / (2 * a + b + c),
              jaccard = (b + c) / (a + b + c))
  as.vector(v)
}

# null communities in batches: a list of k sparse matrices per call
.null_batches <- function(x, model, reps, burnin, thin, chunk = 5e7, ...) {
  if (model == "tipshuffle")                           # species labels shuffled
    return(function(k) lapply(seq_len(k), function(r) x[, sample.int(ncol(x))]))
  nm <- vegan::nullmodel(as.matrix(x), model)
  first <- TRUE
  function(k) {
    sm <- stats::simulate(nm, nsim = k, burnin = if (first) burnin else 0, thin = thin, ...)
    first <<- FALSE
    if (nm$commsim$isSeq) nm <<- vegan::nullmodel(sm[, , k], model)  # carry the chain on
    lapply(seq_len(k), function(r) Matrix(sm[, , r] > 0, sparse = TRUE) * 1)
  }
}

#' Phylogenetic beta diversity standardized for species beta diversity
#'
#' This function computes the standard effect size of pairwise phylogenetic
#' beta diversity against null communities, using sparse matrices so that very
#' large community matrices spanning thousands of taxa and sites can be
#' randomized quickly.
#'
#' Pairwise phylogenetic dissimilarity is computed for each null community
#' from the branch lengths shared by and unique to each pair of sites, in one
#' sparse cross-product, and only running sums are kept, so memory does not
#' grow with the number of null communities.
#'
#' The default null model, \dQuote{tipshuffle}, shuffles species across the
#' tips of the tree. Which species occur together is kept, so species beta
#' diversity is unchanged and the effect size measures phylogenetic turnover
#' beyond species turnover. All presence-absence null models of
#' \code{\link[vegan]{commsim}} can also be used; these also randomize which
#' species occur together.
#'
#' @param x  a (sparse) community matrix, i.e., an object of class
#' matrix or Matrix. Abundances are converted to presence-absence.
#' @param phy a phylogenetic tree (object of class phylo).
#' @param reps Number of null communities.
#' @param index.family the dissimilarity index: \dQuote{simpson} (turnover),
#' \dQuote{sorensen} or \dQuote{jaccard}.
#' @param model The null model: \dQuote{tipshuffle} (species shuffled across
#' the tips of the tree; \dQuote{colwise} is the same) or any presence-absence
#' method of \code{\link[vegan]{commsim}} (\dQuote{r00}, \dQuote{r0},
#' \dQuote{r1}, \dQuote{r2}, \dQuote{c0}, \dQuote{quasiswap},
#' \dQuote{curveball}, \dQuote{swap}, ...). \dQuote{rowwise} keeps the
#' frequency of each species and scatters it across sites (\dQuote{c0}).
#' @param burnin,thin Burn-in and thinning of sequential null models
#' (\dQuote{swap}, \dQuote{tswap}, \dQuote{curveball}); see
#' \code{\link[vegan]{simulate.nullmodel}}. Successive matrices of a chain
#' are nearly identical, so thinning is needed for a correct null SD.
#' @param \dots Further arguments passed to
#' \code{\link[vegan]{simulate.nullmodel}}.
#' @rdname phylobeta_ses
#' @importFrom stats sd as.dist
#' @importFrom ape keep.tip
#' @importFrom Matrix Diagonal tcrossprod
#' @references
#' Proches, S., Wilson, J.R.U. & Cowling, R.M. (2006) How much evolutionary
#' history in a 10 x 10m plot? \emph{Proceedings of Royal Society B}
#' \strong{273}: 1143-1148.
#'
#' Baselga, A. (2010) Partitioning the turnover and nestedness components of
#' beta diversity. \emph{Global Ecology and Biogeography} \strong{19}: 134-143.
#' @seealso \code{\link{phylobeta}}, \code{\link{PD_ses}},
#' \code{\link[vegan]{commsim}}
#' @examples
#' library(ape)
#' library(Matrix)
#' tree <- read.tree(text ="((t1:1,t2:1)N2:1,(t3:1,t4:1)N3:1)N1;")
#' com <- sparseMatrix(c(1,3,4,1,4,5,1,2,3,4,5,6,3,4,6),
#'   c(1,1,1,2,2,2,3,3,3,3,3,3,4,4,4),x=1,
#'   dimnames = list(paste0("g", 1:6), tree$tip.label))
#'
#' phylobeta_ses(com, tree, reps = 99)
#' phylobeta_ses(com, tree, model = "curveball", reps = 99)
#'
#' @return A list of dist objects, one value for each pair of sites
#' \itemize{
#'   \item phylobeta_obs: Observed phylogenetic beta diversity
#'   \item phylobeta_rand_mean: Mean in null communities
#'   \item phylobeta_rand_sd: Standard deviation in null communities
#'   \item phylobeta_obs_z: Standardized effect size
#'   \eqn{= (phylobeta_obs - phylobeta_rand_mean) / phylobeta_rand_sd};
#'   NA where the null SD is zero
#'   \item phylobeta_pvalue: P-value (quantile) of the observed value among
#'   null values \eqn{= rank / (reps + 1)}; small values mean lower turnover
#'   than expected
#'   \item reps: Number of null communities
#' }
#' @export
phylobeta_ses <- function(x, phy, index.family = "simpson", model = "tipshuffle",
                          reps = 1000, burnin = 1000, thin = 100, ...) {
  index.family <- match.arg(index.family, c("simpson", "sorensen", "jaccard"))
  model <- switch(model[1], colwise = "tipshuffle", rowwise = "c0", model[1])
  if (inherits(x, "matrix")) x <- Matrix(x, sparse = TRUE)
  colnames(x) <- gsub(" ", "_", colnames(x))
  p <- keep.tip(phy, intersect(phy$tip.label, colnames(x)))
  x <- as(x[, p$tip.label, drop = FALSE], "CsparseMatrix")
  x@x[] <- 1
  x <- drop0(x)
  P <- .pd_paths(p)
  obs <- .beta_pairs(x, P, index.family)
  a <- list(s1 = 0, s2 = 0, lo = 0, hi = 0, eq = 0)
  nxt <- .null_batches(x, model, reps, burnin, thin, ...)
  per <- max(1, floor(2e7 / max(length(obs), prod(dim(x)))))
  done <- 0
  while (done < reps) {
    k <- min(per, reps - done)
    a <- .acc(a, obs, vapply(nxt(k), .beta_pairs, obs, P = P, index = index.family))
    done <- done + k
  }
  r <- .ses_table(obs, a$s1, a$s2, a$lo, a$hi, a$eq, reps)
  r$obs.z[!is.finite(r$obs.z)] <- NA
  d <- function(v) structure(v, Labels = rownames(x), Size = nrow(x), class = "dist",
                             Diag = FALSE, Upper = FALSE)
  list(phylobeta_obs = d(obs), phylobeta_rand_mean = d(r$rand.mean),
       phylobeta_rand_sd = d(r$rand.sd), phylobeta_obs_z = d(r$obs.z),
       phylobeta_pvalue = d(r$pvalue), reps = reps)
}
