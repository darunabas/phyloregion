# Explained variance for k = 1, ..., K clusters of a dendrogram, read straight
# from the dist object (never expanded to a full matrix). The within-cluster
# sum of squares of a cluster C is sum(d^2 within C) / |C|. Going from k to
# k + 1 clusters splits one cluster in two, so only the rows of the smaller
# half are read.

# squared distances from site i to every site (one row of the dist object)
.d2_row <- function(d, n, i) {
  j <- seq_len(n)
  lo <- j < i
  hi <- j > i
  r <- numeric(n)
  r[lo] <- d[n * (j[lo] - 1) - j[lo] * (j[lo] - 1) / 2 + i - j[lo]]
  r[hi] <- d[n * (i - 1) - i * (i - 1) / 2 + j[hi] - i]
  r^2
}

# sum of squared distances within a and between a and b
.d2_sums <- function(d, n, a, b) {
  s <- c(within = 0, between = 0)
  for (i in a) {
    r <- .d2_row(d, n, i)
    s <- s + c(sum(r[a]) / 2, sum(r[b]))
  }
  s
}

# sum of squared distances, in chunks to save memory
.d2_total <- function(d, chunk = 1e7) {
  s <- 0
  for (i in seq(1, length(d), by = chunk)) {
    v <- d[i:min(length(d), i + chunk - 1)]
    s <- s + sum(v * v)
  }
  s
}

css.hclust <- function(dist.obj, hclust.obj, k = 20) {
  n <- attr(dist.obj, "Size")
  k <- min(k, n)
  cl <- cutree(hclust.obj, k = seq_len(k))
  S <- .d2_total(dist.obj)  # sum of squared distances within each cluster
  tss <- S / n
  wss <- c(tss, numeric(k - 1))
  for (h in seq_len(k)[-1]) {
    p <- cl[, h - 1]
    q <- cl[, h]
    up <- p[match(seq_len(h), q)]          # parent of each cluster
    kids <- which(up == up[duplicated(up)])
    m <- tabulate(q, h)
    kids <- kids[order(m[kids])]           # smaller half first
    a <- which(q == kids[1])
    s <- .d2_sums(dist.obj, n, a, which(q == kids[2]))
    sp <- S[up[kids[1]]]
    S <- S[up]
    S[kids] <- c(s[["within"]], max(0, sp - s[["within"]] - s[["between"]]))
    wss[h] <- sum(S / m)
  }
  ret <- data.frame(k = seq_len(k), ev = (tss - wss) / tss, totbss = tss - wss,
                    tss = tss)
  attr(ret, "meta") <- list(cmethod = "hclust", dist.obj = dist.obj, k = k,
                            hclust.obj = hclust.obj)
  class(ret) <- c("css.multi", class(ret))
  ret
}

elbow <- function(x, inc.thres, ev.thres, precision = 3, print.warning = TRUE) {
  if (!inherits(x, "css.multi")) {
    stop("`x' should be an object of class `css.multi' from package GMD.")
  }

  if (inc.thres > 1 | inc.thres < 0) {
    stop("`inc.thres' should be a percentage value, ranging from 0 to 1.")
  }

  if (ev.thres > 1 | ev.thres < 0) {
    stop("`ev.thres' should be a percentage value, ranging from 0 to 1.")
  }

  if (length(inc.thres) > 1) {
    if (print.warning)
      warning("`inc.thres' has a length more than one; the 1st value is used.")
    inc.thres <- inc.thres[1]
  }

  if (length(ev.thres) > 1) {
    if (print.warning)
      warning("`ev.thres' has a length more than one; the 1st value is used.")
    ev.thres <- ev.thres[1]
  }

  ## increment (the first derivative) of totbss
  x$inc <- c(x$ev[-1] - x$ev[-nrow(x)], NA)
  ## x$dev1 <- x$inc
  ## x$dev2 <- c(x$dev1[-1]-x$dev1[-nrow(x)], NA)

  x$inc <- c(x$ev[-1] - x$ev[-nrow(x)], 0)

  ## print(x)
  ## cat(sprintf("x$ev=%s,x$inc=%s\n",x$ev,x$inc))
  k1 <- x[x$ev - ev.thres >= -0.1**precision, "k"][1]
  k2 <- x[-nrow(x), ][inc.thres - x[-nrow(x), ]$inc >= -0.1**precision, "k"][1]

  if (is.na(k1)) {
    if (print.warning)
      warning(sprintf("The explained variances is smaller than `ev.thres' when k=c(%s:%s); increase `k' or decrease `ev.thres' would help.", 1, max(x$k)))
  }
  if (is.na(k2)) {
    if (print.warning)
      warning(sprintf("The increment of explained variance is larger than `inc.thres' when k=c(%s:%s); increase `k' or increase `inc.thres' would help.", 1, max(x$k)))
  }

  k <- max(k1, k2)
  ret <- list(k = k, ev = x$ev[x$k == k], inc.thres = inc.thres,
              ev.thres = ev.thres)
  class(ret) <- c("elbow", class(ret))
  return(ret)
}



elbow.batch <- function(x, inc.thres = c(0.01, 0.05, 0.1),
                        ev.thres = c(0.95, 0.9, 0.8, 0.75, 0.67, 0.5, 0.33),
                        precision = 3) {
  ret <- NULL
  inc.thres <- sort(inc.thres, decreasing = FALSE)
  ev.thres <- sort(ev.thres, decreasing = TRUE)
  for (i.ev.thres in ev.thres) {
    for (i.inc.thres in inc.thres) {
      res <- elbow(x, inc.thres = i.inc.thres, ev.thres = i.ev.thres,
                   precision = precision, print.warning = FALSE)
      k <- res$k
      if (!is.na(k)) {
        info <- sprintf("A \"good\" k=%s (EV=%.2f) is detected when the EV is no less than %s\nand the increment of EV is no more than %s for a bigger k.\n", k, res$ev, i.ev.thres, i.inc.thres)
        ret <- list(k = k, ev = res$ev, inc.thres = i.inc.thres,
                    ev.thres = i.ev.thres)
        attr(ret, "description") <- info
        class(ret) <- c("elbow", class(ret))
        return(ret)
      }
    }
  }
  if (is.null(ret)) {
    stop("A good `k' is not available with provided inc.thres and ev.thres; please make adjustment, e.g. decrease `ev.thres', increase `inc.thres' or increase `k'.")
  }
}


#' Determine optimal number of clusters
#'
#' This function divides the hierarchical dendrogram into meaningful
#' clusters ("phyloregions"), based on the ‘elbow’ or ‘knee’ of
#' an evaluation graph that corresponds to the point of optimal curvature.
#
#' @param x a numeric matrix, data frame or \dQuote{dist} object.
#' @param method the agglomeration method to be used. This should
#' be (an unambiguous abbreviation of) one of \dQuote{ward.D}, \dQuote{ward.D2},
#' \dQuote{single}, \dQuote{complete}, \dQuote{average} (= UPGMA),
#' \dQuote{mcquitty} (= WPGMA),
#' \dQuote{median} (= WPGMC) or \dQuote{centroid} (= UPGMC).
#' @param k numeric, the upper bound of the number of clusters to
#' compute. DEFAULT: 20 or the number of observations (if less than 20).
#' @keywords phyloregion
#' @importFrom stats hclust as.dist
#'
#' @references
#' Salvador, S. & Chan, P. (2004) \emph{Determining the number of
#' clusters/segments in hierarchical clustering/segmentation algorithms}.
#' Proceedings of the Sixteenth IEEE International Conference on Tools
#' with Artificial Intelligence, pp. 576–584. Institute of Electrical
#' and Electronics Engineers, Piscataway, New Jersey, USA.
#'
#' Zhao, X., Valen, E., Parker, B.J. & Sandelin, A. (2011) Systematic
#' clustering of transcription start site landscapes.
#' \emph{PLoS ONE} \strong{6}: e23409.
#'
#' @return a list containing the following as returned from the GMD
#' package (Zhao et al. 2011):
#' \itemize{
#'   \item \code{k}:	optimal number of clusters (bioregions)
#'   \item \code{totbss}:	total between-cluster sum-of-square
#'   \item \code{tss}:	total sum of squares of the data
#'   \item \code{ev}:	explained variance given k
#' }
#' @examples
#' data(africa)
#' tree <- africa$phylo
#' bc <- beta_diss(africa$comm)
#' (d <- optimal_phyloregion(bc[[1]], k=15))
#' plot(d$df$k, d$df$ev, ylab = "Explained variances",
#'   xlab = "Number of clusters")
#' lines(d$df$k[order(d$df$k)], d$df$ev[order(d$df$k)], pch = 1)
#' points(d$optimal$k, d$optimal$ev, pch = 21, bg = "red", cex = 3)
#' points(d$optimal$k, d$optimal$ev, pch = 21, bg = "red", type = "h")
#' @export
optimal_phyloregion <- function(x, method = "average", k = 20) {
  d <- as.dist(x)
  m <- css.hclust(d, hclust(d, method = method), k = k)
  list(df = m, optimal = elbow.batch(m))
}
