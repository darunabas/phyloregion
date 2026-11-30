#' Mean distance matrix from a set of distance matrices
#'
#' This function generates the mean pairwise distance matrix from a set of
#' many pairwise distance matrices. Matrices can differ in their sites; each
#' pair is averaged over the matrices that contain it, and pairs that never
#' occur together are \code{NA}.
#'
#' @param files a vector of file names of square pairwise distance matrices
#' stored as CSV (with site names in the first column) or .rds, or a list of
#' \code{dist} objects or square matrices.
#' @param trace Trace the function; trace = 2 or higher will be more voluminous.
#' @param ... Further arguments passed to \code{read.csv}.
#' @rdname mean_dist
#' @return average distance matrix
#' @importFrom utils read.csv txtProgressBar setTxtProgressBar
#' @examples
#' d <- lapply(1:3, function(i) dist(matrix(runif(20), 5,
#'             dimnames = list(letters[1:5], NULL))))
#' mean_dist(d)
#' f <- file.path(tempdir(), paste0("mat", 1:3, ".csv"))
#' for (i in 1:3) write.csv(as.matrix(d[[i]]), f[i])
#' mean_dist(f)
#'
#' @export
mean_dist <- function(files, trace = 1, ...){
  rd <- function(x) {
    if (is.character(x)) x <- if (grepl("\\.rds$", x, ignore.case = TRUE))
      readRDS(x) else read.csv(x, row.names = 1, check.names = FALSE, ...)
    x <- as.matrix(x)
    rownames(x) <- colnames(x)
    x
  }
  grow <- function(m, nm) {
    z <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm))
    z[rownames(m), rownames(m)] <- m
    z
  }
  if (is.character(files)) files <- as.list(files)
  res <- tmp <- matrix(0, 0, 0, dimnames = list(NULL, NULL))
  if (interactive() && trace > 0) {
    pb <- txtProgressBar(min = 0, max = length(files), style = 3,
                         width = getOption("width")/2L)
  }
  for(i in seq_along(files)){
    d <- rd(files[[i]])
    dnam <- colnames(d)
    if (any(!(dnam %in% rownames(res)))) {
      nm <- union(rownames(res), dnam)
      res <- grow(res, nm)
      tmp <- grow(tmp, nm)
    }
    res[dnam,dnam] <- res[dnam,dnam] + d
    tmp[dnam,dnam] <- tmp[dnam,dnam] + 1L
    if (interactive() && trace > 0) setTxtProgressBar(pb, i)
  }
  res <- res / tmp
  res[tmp == 0L] <- NA
  tips <- sort(rownames(res))
  as.dist(res[tips, tips])
}
