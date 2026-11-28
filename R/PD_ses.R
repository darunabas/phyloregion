simtree <- function (phy) {
    phy$tip.label <- phy$tip.label[sample(length(phy$tip.label))]
    return(phy)
}

# tip-by-node incidence (each tip and all its ancestors) and branch lengths
.pd_paths <- function(phy) {
  el <- numeric(max(phy$edge))
  el[phy$edge[, 2]] <- phy$edge.length
  anc <- Ancestors(phy, seq_along(phy$tip.label))
  anc <- mapply(c, seq_along(phy$tip.label), anc, SIMPLIFY = FALSE)
  M <- sparseMatrix(rep(seq_along(anc), lengths(anc)), unlist(anc), x = 1,
                    dims = c(length(anc), length(el)))
  list(M = M, el = el, el0 = seq_along(phy$tip.label))
}

# PD of each row of a presence-absence matrix
.pd_rows <- function(x, P) {
  y <- x %*% P$M
  y@x[] <- 1
  as.vector(y %*% P$el)
}

# random rows of s species each, drawn without replacement with weights w
# (NULL = equal weights, vegan r0; occurrences or their squares, r1 and r2)
.draw_rows <- function(s, n, w = NULL) {
  j <- unlist(lapply(s, function(z) sample.int(n, z, prob = w)))
  sparseMatrix(rep(seq_along(s), s), j, x = 1, dims = c(length(s), n))
}

# null PD of one site when each species keeps its number of occurrences and
# these are scattered at random across sites: species j is present with
# probability k_j / N, independently of the others, the same for every site
.pd_null_frequency <- function(prob, reps, P, chunk = 5e6) {
  n <- length(prob)
  per <- max(1, floor(chunk / n))
  unlist(lapply(seq(1, reps, by = per), function(r0) {
    r <- min(reps, r0 + per - 1) - r0 + 1
    z <- which(matrix(runif(r * n), r) < rep(prob, each = r), arr.ind = TRUE)
    .pd_rows(sparseMatrix(z[, 1], z[, 2], x = 1, dims = c(r, n)), P)
  }))
}

# null PD for each richness value s, with species weights w (NULL = equal)
.pd_null_richness_w <- function(s, w, reps, P, chunk = 5e6) {
  out <- matrix(NA_real_, length(s), reps)
  per <- max(1, floor(chunk / max(1, sum(s))))
  for (r0 in seq(1, reps, by = per)) {
    r <- r0:min(reps, r0 + per - 1)
    k <- rep(s, length(r))
    out[, r] <- .pd_rows(.draw_rows(k, length(P$el0), w), P)
  }
  out
}

# null PD of one site under vegan r00 (total fill kept, cells equiprobable):
# richness is hypergeometric and species are equiprobable, the same for every site
.pd_null_r00 <- function(x, reps, P, chunk = 5e6) {
  N <- prod(dim(x)); f <- length(x@x); n <- ncol(x)
  s <- rhyper(reps, f, N - f, n)
  per <- max(1, floor(chunk / max(1, mean(s))))
  unlist(lapply(seq(1, reps, by = per), function(r0)
    .pd_rows(.draw_rows(s[r0:min(reps, r0 + per - 1)], n), P)))
}

# PD of k column-shuffled copies of x (species drawn at random, richness kept),
# stacked into one sparse product; a sites x k matrix
.pd_shuffle <- function(x, k, P) {
  i <- x@i + 1; j <- rep(seq_len(ncol(x)), diff(x@p)); n <- nrow(x)
  jj <- unlist(lapply(seq_len(k), function(r) sample.int(ncol(x))[j]))
  y <- sparseMatrix(i + rep((seq_len(k) - 1) * n, each = length(i)), jj, x = 1,
                    dims = c(n * k, ncol(x)))
  matrix(.pd_rows(y, P), n)
}

# add one batch of site-by-replicate null values to running sums
.acc <- function(a, obs, Y) {
  tol <- 1e-9 * max(1, abs(obs))
  a$s1 <- a$s1 + rowSums(Y); a$s2 <- a$s2 + rowSums(Y^2)
  a$hi <- a$hi + rowSums(Y < obs - tol); a$lo <- a$lo + rowSums(Y > obs + tol)
  a$eq <- a$eq + ncol(Y) - rowSums(Y < obs - tol) - rowSums(Y > obs + tol)
  a
}

# vegan null model: simulate in batches, PD of each batch in one sparse product;
# sequential models carry the chain on from the last matrix of each batch
.pd_null_vegan <- function(x, method, reps, P, obs, burnin = 0, thin = 1, chunk = 5e7, ...) {
  nm <- vegan::nullmodel(as.matrix(x), method)
  a <- list(s1 = 0, s2 = 0, lo = 0, hi = 0, eq = 0)
  per <- max(1, floor(chunk / prod(dim(x))))
  done <- 0
  while (done < reps) {
    k <- min(per, reps - done)
    sm <- stats::simulate(nm, nsim = k, burnin = if (done == 0) burnin else 0, thin = thin, ...)
    z <- which(sm > 0, arr.ind = TRUE)
    y <- sparseMatrix(z[, 1] + (z[, 3] - 1) * nrow(x), z[, 2], x = 1,
                      dims = c(nrow(x) * k, ncol(x)))
    a <- .acc(a, obs, matrix(.pd_rows(y, P), nrow(x)))
    if (nm$commsim$isSeq) nm <- vegan::nullmodel(sm[, , k], method)
    done <- done + k
  }
  a
}

# compare observed values with one set of null draws
.compare <- function(obs, y) {
  ys <- sort(y)
  tol <- 1e-9 * max(1, abs(ys))
  le <- findInterval(obs + tol, ys)                    # nulls <= obs
  hi <- findInterval(obs - tol, ys)                    # nulls < obs
  list(s1 = sum(y), s2 = sum(y^2), hi = hi, eq = le - hi, lo = length(y) - le)
}

# summary of observed values against null draws
.ses_table <- function(obs, s1, s2, lo, hi, eq, q) {
  m <- s1 / q
  sdv <- sqrt(pmax(0, (s2 - q * m^2) / (q - 1)))
  rk <- 1 + hi + eq / 2                               # rank of obs among obs and nulls
  data.frame(obs = obs, rand.mean = m, rand.sd = sdv, obs.z = (obs - m) / sdv,
             obs.rank = rk, obs_c_upper = hi, obs_c_lower = lo, obs_q = q,
             obs_pvalue_upper = hi / q, obs_pvalue_lower = lo / q,
             pvalue = rk / (q + 1))
}

#' Phylogenetic diversity standardized for species richness
#'
#' This function computes the standard effect size of PD against null
#' communities from any of the presence-absence null models of
#' \code{\link[vegan]{commsim}}, using sparse matrices so that very large
#' community matrices spanning thousands of taxa and sites can be randomized
#' quickly.
#'
#' PD depends only on which species are present, so the null models are those
#' of \code{vegan} for presence-absence data. For five of them the null
#' distribution of each site is computed exactly without simulating whole
#' matrices: under \dQuote{r0}, \dQuote{r1} and \dQuote{r2} (richness of each
#' site kept) the null PD of a site depends only on its richness, so it is
#' computed once per distinct richness value; under \dQuote{c0} (frequency of
#' each species kept) a species occupying \eqn{k} of \eqn{N} sites is present
#' in any one site with probability \eqn{k/N}, independently of the others,
#' and under \dQuote{r00} (total number of presences kept) richness is
#' hypergeometric with species equiprobable, so every site shares one null.
#' The other models (e.g. \dQuote{quasiswap}, \dQuote{curveball},
#' \dQuote{swap}, which keep both richness and frequencies) are simulated with
#' \code{\link[vegan]{simulate.nullmodel}} in batches, and the PD of each
#' batch is computed in one sparse matrix product.
#'
#' @param x  a (sparse) community matrix, i.e. an object of class matrix or
#' Matrix. Abundances are converted to presence-absence.
#' @param phy a phylogenetic tree (object of class phylo).
#' @param reps Number of null communities.
#' @param metric The phylodiversity measure to compute.
#' @param model The null model: any presence-absence method of
#' \code{\link[vegan]{commsim}} (\dQuote{r00}, \dQuote{r0}, \dQuote{r1},
#' \dQuote{r2}, \dQuote{c0}, \dQuote{quasiswap}, \dQuote{greedyqswap},
#' \dQuote{backtrack}, \dQuote{swap}, \dQuote{tswap}, \dQuote{curveball}),
#' or one of the earlier names:
#' \itemize{
#' \item \dQuote{tipshuffle}: shuffles tip labels across the tree
#' (phylogenetic null). For presence-absence PD this is the same null as
#' \dQuote{r0}.
#' \item \dQuote{rowwise}: keeps the number of occurrences of each species
#' and scatters them across sites (\dQuote{c0}).
#' \item \dQuote{colwise}: keeps site richness and draws species at random
#' (\dQuote{r0}).}
#' @param burnin,thin Burn-in and thinning of sequential null models
#' (\dQuote{swap}, \dQuote{tswap}, \dQuote{curveball}); see
#' \code{\link[vegan]{simulate.nullmodel}}. Successive matrices of a chain
#' are nearly identical, so without thinning the null SD is too small and the
#' effect sizes too large; on the \code{africa} data \code{thin = 100} gives
#' the same effect sizes as \dQuote{quasiswap}.
#' @param fast Logical, use the exact routes above where available. With
#' \code{FALSE} every model is simulated with \code{vegan}.
#' @param \dots Further arguments passed to \code{\link[vegan]{simulate.nullmodel}}.
#' @rdname PD_ses
#' @importFrom stats sd var rhyper runif
#' @importFrom ape keep.tip
#' @importFrom phangorn Ancestors
#' @importFrom Matrix sparseMatrix
#' @references
#' Proches, S., Wilson, J.R.U. & Cowling, R.M. (2006) How much evolutionary
#' history in a 10 x 10m plot? \emph{Proceedings of Royal Society B}
#' \strong{273}: 1143-1148.
#'
#' Gotelli, N.J. (2000) Null model analysis of species co-occurrence
#' patterns. \emph{Ecology} \strong{81}: 2606-2621.
#' @seealso \code{\link[vegan]{commsim}}, \code{\link[vegan]{nullmodel}}
#' @examples
#' library(ape)
#' library(Matrix)
#' tree <- read.tree(text ="((t1:1,t2:1)N2:1,(t3:1,t4:1)N3:1)N1;")
#' com <- sparseMatrix(c(1,3,4,1,4,5,1,2,3,4,5,6,3,4,6),
#'   c(1,1,1,2,2,2,3,3,3,3,3,3,4,4,4),x=1,
#'   dimnames = list(paste0("g", 1:6), tree$tip.label))
#'
#' PD_ses(com, tree, model = "r0", reps = 99)
#' PD_ses(com, tree, model = "c0", reps = 99)
#' PD_ses(com, tree, model = "curveball", reps = 99)
#'
#' @return A data frame of results for each community or grid cell
#' \itemize{
#'   \item ID: Site identity
#'   \item pd_obs: Observed PD in community
#'   \item pd_rand.mean: Mean PD in null communities
#'   \item pd_rand.sd: Standard deviation of PD in null communities
#'   \item pd_obs.z: Standardized effect size of PD vs. null communities
#'   \eqn{= (pd_obs - pd_rand.mean) / pd_rand_sd}
#'   \item pd_obs.rank: Rank of observed PD vs. null communities
#'   \item pd_obs_c_upper: Number of times observed value > random value
#'   \item pd_obs_c_lower: Number of times observed value < random value
#'   \item pd_obs_q: Number of random values used for comparison
#'   \item pd_obs_pvalue_upper: Share of times observed value > random value
#'   \item pd_obs_pvalue_lower: Share of times observed value < random value
#'   \item pd_pvalue: P-value (quantile) of observed PD vs. null communities
#'   \eqn{= pd_obs.rank / (reps + 1)}
#'   \item signif: Significance class
#' }
#' @export
PD_ses <- function(x, phy, model = "tipshuffle", reps = 10, metric = "pd",
                   burnin = 1000, thin = 100, fast = TRUE, ...) {
  model <- switch(model, tipshuffle = "r0", colwise = "r0", rowwise = "c0", model)
  if (inherits(x, "matrix")) x <- Matrix(x, sparse = TRUE)
  colnames(x) <- gsub(" ", "_", colnames(x))
  p <- keep.tip(phy, intersect(phy$tip.label, colnames(x)))
  x <- x[, p$tip.label, drop = FALSE]
  x <- as(x, "CsparseMatrix")
  x@x[] <- 1                                          # presence-absence
  x <- drop0(x)
  P <- .pd_paths(p)
  obs <- .pd_rows(x, P)
  n <- length(obs)
  a <- list(s1 = numeric(n), s2 = numeric(n), lo = numeric(n), hi = numeric(n), eq = numeric(n))
  put <- function(a, i, k) { for (v in names(a)) a[[v]][i] <- k[[v]]; a }
  s <- tabulate(x@i + 1, n)                           # richness of each site
  f <- diff(x@p)                                      # occurrences of each species
  if (fast && model %in% c("r0", "r1", "r2")) {
    w <- switch(model, r0 = NULL, r1 = f, r2 = f^2)
    u <- sort(unique(s))
    if (is.null(w) && sum(u) > length(x@x)) {         # few shared richness values:
      per <- max(1, floor(5e6 / length(x@x)))
      for (r0 in seq(1, reps, by = per))
        a <- .acc(a, obs, .pd_shuffle(x, min(per, reps - r0 + 1), P))
    } else {
      Y <- .pd_null_richness_w(u, w, reps, P)
      for (g in seq_along(u)) {
        i <- which(s == u[g])
        a <- put(a, i, .compare(obs[i], Y[g, ]))
      }
    }
  } else if (fast && model %in% c("c0", "r00")) {     # one null shared by all sites
    y <- if (model == "c0") .pd_null_frequency(f / n, reps, P) else .pd_null_r00(x, reps, P)
    a <- put(a, seq_len(n), .compare(obs, y))
  } else {
    a <- .pd_null_vegan(x, model, reps, P, obs, burnin = burnin, thin = thin, ...)
  }
  res <- .ses_table(obs, a$s1, a$s2, a$lo, a$hi, a$eq, rep(reps, n))
  res <- data.frame(ID = rownames(x), res)
  colnames(res)[-1] <- paste(metric, colnames(res)[-1], sep = "_")
  lo <- res[[paste0(metric, "_obs_pvalue_lower")]]
  hi <- res[[paste0(metric, "_obs_pvalue_upper")]]
  res$signif <- ifelse(is.na(lo) | is.na(hi), NA_character_,
                ifelse(lo > 0.99, "a_< 0.01",
                ifelse(lo > 0.975, "b_< 0.025",
                ifelse(hi > 0.99, "e_> 0.99",
                ifelse(hi > 0.975, "d_> 0.975", "c_not significant")))))
  res
}
