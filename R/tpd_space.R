# Global trait space (functional spectra) and responses mapped onto it,
# after Carmona et al. (2021, Science Advances 7: eabf2675).

# internally used in tpd_space: mixed traits -> standardized matrix
.trait_matrix <- function(trait) {
  num <- Filter(is.numeric, trait)
  cat <- Filter(function(v) is.character(v) || is.factor(v), trait)
  Z <- if (ncol(num)) scale(as.matrix(num)) else NULL
  for (v in names(cat)) {
    f <- factor(cat[[v]])
    D <- model.matrix(~ f - 1, data.frame(f = f))
    colnames(D) <- paste0(v, ":", levels(f))
    p <- colMeans(D)
    Z <- cbind(Z, sweep(D, 2, p) / sqrt(1 - sum(p^2)))
  }
  rownames(Z) <- rownames(trait)
  Z
}

# internally used: density of a set of species on the grid of a tpd_space
.space_density <- function(s, species = NULL) {
  a <- s$scores
  if (!is.null(species)) {
    species <- intersect(gsub(" ", "_", species), rownames(a))
    if (length(species) < 2) stop("Fewer than 2 species found in the trait space!")
    a <- a[species, , drop = FALSE]
  }
  kern <- function(j) {
    K <- outer(a[, j], s$mids[[j]], function(u, m) dnorm(m, u, s$bw[j]))
    K / rowSums(K)
  }
  crossprod(kern(1), kern(2)) / nrow(a)
}

# internally used: cumulative density from the densest cell (Carmona's
# "quantiles"): 0 at the peak, 0.5 bounds the densest half, 1 everywhere else
.space_quantile <- function(D) {
  o <- order(D, decreasing = TRUE)
  q <- D
  q[o] <- cumsum(D[o])
  q[D <= 0] <- 1
  q
}

# internally used: color bar in the right margin of the current plot
.colorbar <- function(col, zlim, at, title) {
  u <- par("usr")
  w <- diff(u[1:2])
  x0 <- u[2] + 0.04 * w
  x1 <- x0 + 0.035 * w
  y <- seq(u[3], u[4], length.out = length(col) + 1)
  op <- par(xpd = NA)
  on.exit(par(op))
  rect(x0, y[-length(y)], x1, y[-1], col = col, border = NA)
  rect(x0, u[3], x1, u[4], border = "grey30", lwd = 0.5)
  yy <- u[3] + (at - zlim[1]) / diff(zlim) * (u[4] - u[3])
  segments(x0, yy, x1, yy, col = "grey20", lwd = 0.5)
  text(x1 + 0.01 * w, yy, format(at), adj = 0, cex = 0.7)
  text((x0 + x1) / 2, u[4] + 0.03 * (u[4] - u[3]), title, adj = c(0.5, 0),
       cex = 0.75)
}


#' Global trait space (functional spectrum) of a set of species
#'
#' \code{tpd_space} places species in a two-dimensional trait space defined by
#' the first two principal components of their traits, and estimates how
#' densely species fill each part of it, as in the global functional spectra
#' of Carmona et al. (2021). The \code{plot} method draws the spectrum: the
#' density of species as quantiles, the 0.5 (hotspots) and 0.99 contours, the
#' direction and weight of each trait, and the amount of space occupied.
#'
#' @param trait A data frame with the first column labeled \dQuote{species}
#' and the remaining columns containing continuous (numeric) and/or
#' categorical (character or factor) functional traits.
#' @param bins Number of grid marks along each axis.
#' @param bw Kernel width for each of the two axes. The default is
#' \code{bw.nrd0} of each axis.
#' @param cut The grid extends \code{cut} kernel widths beyond the outermost
#' species.
#' @details Continuous traits are standardized to mean 0 and standard
#' deviation 1, so transform skewed traits (e.g. log) beforehand. Each level
#' of a categorical trait becomes a centered indicator, scaled so that the
#' trait as a whole has unit variance. The density is the average of one
#' normal kernel per species, so it sums to 1 over the grid.
#' @return An object of class \code{tpd_space}: a list with the species
#' \code{scores} on the first two axes, the trait \code{loadings}, the
#' \code{variance} explained by each axis, the kernel widths \code{bw}, the
#' grid \code{mids}, the \code{density} of all species on the grid, the
#' \code{cell} area, and the \code{occupied} trait space, the area holding
#' 50\% and 99\% of the density (in squared standard deviations).
#' @references
#' Carmona, C.P., Tamme, R., Partel, M. et al. (2021) Erosion of global
#' functional diversity across the tree of life. \emph{Science Advances}
#' \strong{7}: eabf2675.
#'
#' Diaz, S., Kattge, J., Cornelissen, J.H.C. et al. (2016) The global spectrum
#' of plant form and function. \emph{Nature} \strong{529}: 167--171.
#' @seealso \code{\link{tpd_response}}, \code{\link{tpd_alpha}},
#' \code{\link{tpd_groups}}
#' @examples
#' data(africa)
#' tr <- data.frame(species = africa$trait$species,
#'                  height = log10(africa$trait$h_max),
#'                  seed = log10(africa$trait$seed_size),
#'                  habit = africa$trait$habit)
#' s <- tpd_space(tr)
#' s$occupied
#' plot(s)
#'
#' # the spectrum of threatened species only
#' thr <- africa$IUCN$Species[africa$IUCN$IUCN %in% c("CR", "EN", "VU")]
#' plot(s, species = thr, main = "Threatened species")
#' @rdname tpd_space
#' @importFrom stats bw.nrd0 dnorm model.matrix prcomp complete.cases
#' @export
tpd_space <- function(trait, bins = 100, bw = NULL, cut = 3) {
  tm <- .mtchtext(trait)
  tm$species <- gsub(" ", "_", tm$species)
  tm <- tm[!duplicated(tm$species), ]
  tm <- tm[complete.cases(tm), ]
  if (nrow(tm) < 3) stop("Fewer than 3 species with complete traits!")
  rownames(tm) <- tm$species
  tm <- tm[, setdiff(names(tm), "species"), drop = FALSE]
  Z <- .trait_matrix(tm)
  if (ncol(Z) < 2) stop("At least two trait axes are needed!")
  pca <- prcomp(Z)
  a <- pca$x[, 1:2, drop = FALSE]
  colnames(a) <- c("PC1", "PC2")
  if (is.null(bw)) bw <- apply(a, 2, bw.nrd0)
  bw <- rep_len(bw, 2)
  mids <- lapply(1:2, function(j) seq(min(a[, j]) - cut * bw[j],
                                      max(a[, j]) + cut * bw[j],
                                      length.out = bins))
  cell <- prod(vapply(mids, function(m) m[2] - m[1], numeric(1)))
  s <- list(scores = a, loadings = pca$rotation[, 1:2, drop = FALSE],
            variance = pca$sdev^2 / sum(pca$sdev^2), bw = bw, mids = mids,
            cell = cell)
  s$density <- .space_density(s)
  q <- .space_quantile(s$density)
  s$occupied <- c(`50%` = sum(q <= 0.5) * cell, `99%` = sum(q <= 0.99) * cell)
  class(s) <- "tpd_space"
  s
}


#' @param x An object of class \code{tpd_space} or \code{tpd_response}.
#' @param species Optional vector of species names. If given, the spectrum
#' of these species is drawn in the same trait space.
#' @param quantiles The quantiles drawn as thick, labeled contours; the
#' largest one also limits the colored area.
#' @param arrows Logical, whether to draw the trait loadings as arrows.
#' Traits whose loading is less than a tenth of the largest one are left out.
#' @param arrow.length Length of the longest arrow, as a share of the
#' distance from the origin to the nearest edge of the plot.
#' @param points Logical, whether to add the species as points.
#' @param col Colors for the density, from the densest to the sparsest part.
#' @param legend Logical, whether to add the space occupied and a color bar.
#' @param main,xlab,ylab Title and axis labels.
#' @param \dots Further arguments passed to \code{image}.
#' @rdname tpd_space
#' @method plot tpd_space
#' @importFrom graphics image contour arrows text legend box axis par rect
#'   segments points
#' @importFrom grDevices colorRampPalette
#' @export
plot.tpd_space <- function(x, species = NULL, quantiles = c(0.5, 0.99),
                           arrows = TRUE, arrow.length = 0.8, points = FALSE,
                           col = NULL, legend = TRUE, main = "",
                           xlab = NULL, ylab = NULL, ...) {
  D <- if (is.null(species)) x$density else .space_density(x, species)
  q <- .space_quantile(D)
  qmax <- max(quantiles)
  z <- q
  z[z > qmax] <- NA
  if (is.null(col))
    col <- rev(colorRampPalette(c("white", "yellow", "red"), space = "Lab")(100))
  pv <- round(100 * x$variance[1:2], 1)
  if (is.null(xlab)) xlab <- paste0("PC1 (", pv[1], "%)")
  if (is.null(ylab)) ylab <- paste0("PC2 (", pv[2], "%)")
  if (legend) {
    op <- par(mar = pmax(par("mar"), c(0, 0, 0, 5)))
    on.exit(par(op))
  }
  image(x$mids[[1]], x$mids[[2]], z, col = col, zlim = c(0, 1), asp = 1,
        xlab = xlab, ylab = ylab, main = main, axes = FALSE, useRaster = TRUE, ...)
  box()
  axis(1, tcl = 0.3, lwd = 0.8)
  axis(2, las = 1, tcl = 0.3, lwd = 0.8)
  thin <- setdiff(round(seq(0.6, 0.9, 0.1), 2), quantiles)
  contour(x$mids[[1]], x$mids[[2]], q, levels = thin, drawlabels = FALSE,
          lwd = 0.4, col = "grey40", add = TRUE)
  contour(x$mids[[1]], x$mids[[2]], q, levels = quantiles, labcex = 0.6,
          lwd = 1.6, col = "black", add = TRUE)
  if (points) {
    a <- x$scores
    if (!is.null(species)) a <- a[intersect(gsub(" ", "_", species), rownames(a)), , drop = FALSE]
    points(a, pch = 16, cex = 0.5, col = "#333333AA")
  }
  if (arrows) {
    L <- x$loadings
    len <- sqrt(rowSums(L^2))
    L <- L[len >= 0.1 * max(len), , drop = FALSE]   # leave out traits with tiny loadings
    len <- sqrt(rowSums(L^2))
    u <- par("usr")
    r <- min(abs(u))
    m <- arrow.length * r / max(len)
    graphics::arrows(0, 0, m * L[, 1], m * L[, 2], length = 0.06, lwd = 1.2)
    for (i in seq_len(nrow(L))) {
      ang <- atan2(L[i, 2], L[i, 1])
      srt <- ang * 180 / pi
      flip <- srt > 90 || srt < -90
      pos <- m * len[i] + 0.04 * r
      text(pos * cos(ang), pos * sin(ang), rownames(L)[i],
           srt = if (flip) srt + 180 else srt, adj = if (flip) 1 else 0,
           cex = 0.75)
    }
  }
  if (legend) {
    occ <- c(sum(q <= 0.5), sum(q <= 0.99)) * x$cell
    graphics::legend("bottomleft", bty = "n", cex = 0.75,
      legend = c("Space occupied by:", paste0(c("50%", "99%"), " = ",
                                               signif(occ, 3))))
    .colorbar(col, c(0, 1), c(0, 0.5, 0.99), "Density\nquantile")
  }
  invisible(q)
}


#' Map a species property onto the global trait space
#'
#' \code{tpd_response} fits a generalized additive model of a species
#' property (for example whether a species is threatened) against the
#' position of species in the trait space from \code{\link{tpd_space}}, and
#' predicts it over the whole space, as in Fig. 2 of Carmona et al. (2021).
#' The \code{plot} method shows the prediction inside the part of the space
#' occupied by the species with known values.
#'
#' @param space An object of class \code{tpd_space}.
#' @param y A numeric (or logical) vector named by species, for example 1 for
#' threatened and 0 for non-threatened species. Species without a value are
#' left out of the model.
#' @param family A family for \code{mgcv::gam}; the default,
#' \code{binomial()}, is for 0/1 responses.
#' @param \dots Further arguments passed to \code{mgcv::gam}.
#' @return An object of class \code{tpd_response}: a list with the fitted
#' \code{model}, the \code{prediction} on the grid of the trait space, the
#' density quantiles of the species with known values (\code{quantile}), the
#' \code{mean} response, the number of species \code{n}, and the
#' \code{chi.sq} and \code{p.value} of the smooth term.
#' @details Needs the \pkg{mgcv} package. The model is
#' \code{y ~ te(PC1, PC2)}, a tensor-product smooth of the two axes.
#' @references
#' Carmona, C.P., Tamme, R., Partel, M. et al. (2021) Erosion of global
#' functional diversity across the tree of life. \emph{Science Advances}
#' \strong{7}: eabf2675.
#' @seealso \code{\link{tpd_space}}
#' @examples
#' data(africa)
#' tr <- data.frame(species = africa$trait$species,
#'                  height = log10(africa$trait$h_max),
#'                  seed = log10(africa$trait$seed_size),
#'                  habit = africa$trait$habit)
#' s <- tpd_space(tr)
#' threat <- setNames(as.numeric(africa$IUCN$IUCN %in% c("CR", "EN", "VU")),
#'                    africa$IUCN$Species)
#' if (requireNamespace("mgcv", quietly = TRUE)) {
#'   r <- tpd_response(s, threat)
#'   plot(r)
#' }
#' @rdname tpd_response
#' @importFrom stats binomial predict
#' @export
tpd_response <- function(space, y, family = binomial(), ...) {
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("tpd_response needs the mgcv package.")
  if (is.null(names(y))) stop("y needs species names!")
  names(y) <- gsub(" ", "_", names(y))
  y <- y[!is.na(y)]
  sp <- intersect(names(y), rownames(space$scores))
  if (length(sp) < 10) stop("Fewer than 10 species with a value of y in the trait space!")
  d <- data.frame(space$scores[sp, , drop = FALSE], y = as.numeric(y[sp]))
  fit <- mgcv::gam(y ~ te(PC1, PC2), family = family, data = d, ...)
  g <- expand.grid(PC1 = space$mids[[1]], PC2 = space$mids[[2]])
  pr <- matrix(predict(fit, newdata = g, type = "response"),
               length(space$mids[[1]]), length(space$mids[[2]]))
  st <- summary(fit)$s.table
  res <- list(model = fit, prediction = pr,
              quantile = .space_quantile(.space_density(space, sp)),
              mean = mean(d$y), n = nrow(d), chi.sq = unname(st[1, 3]),
              p.value = unname(st[1, "p-value"]), space = space)
  class(res) <- "tpd_response"
  res
}


#' @param threshold Prediction is shown where the density quantile of the
#' species with known values is at most \code{threshold}.
#' @param zlim Range of the color scale. Defaults to 0-1 for a binomial
#' response and to the range of the predictions otherwise.
#' @param levels Values of the labeled contour lines. Defaults to 0.1-0.9 for a
#' binomial response and to pretty values across \code{zlim} otherwise.
#' @param title Title of the color bar.
#' @inheritParams plot.tpd_space
#' @rdname tpd_response
#' @method plot tpd_response
#' @importFrom grDevices hcl.colors
#' @export
plot.tpd_response <- function(x, threshold = 0.999, col = NULL,
                              zlim = NULL, levels = NULL,
                              legend = TRUE, title = "Predicted\nvalue",
                              main = "", xlab = NULL, ylab = NULL, ...) {
  s <- x$space
  z <- x$prediction
  z[x$quantile > threshold] <- NA
  bin <- identical(x$model$family$family, "binomial")
  if (is.null(zlim)) zlim <- if (bin) c(0, 1) else range(z, na.rm = TRUE)
  if (is.null(levels)) levels <- if (bin) seq(0.1, 0.9, 0.1) else pretty(zlim, 8)
  if (is.null(col)) col <- hcl.colors(100, "viridis", rev = TRUE)
  pv <- round(100 * s$variance[1:2], 1)
  if (is.null(xlab)) xlab <- paste0("PC1 (", pv[1], "%)")
  if (is.null(ylab)) ylab <- paste0("PC2 (", pv[2], "%)")
  if (legend) {
    op <- par(mar = pmax(par("mar"), c(0, 0, 0, 5)))
    on.exit(par(op))
  }
  image(s$mids[[1]], s$mids[[2]], pmin(pmax(z, zlim[1]), zlim[2]), col = col,
        zlim = zlim, asp = 1, xlab = xlab, ylab = ylab, main = main,
        axes = FALSE, useRaster = TRUE, ...)
  box()
  axis(1, tcl = 0.3, lwd = 0.8)
  axis(2, las = 1, tcl = 0.3, lwd = 0.8)
  contour(s$mids[[1]], s$mids[[2]], z, levels = levels, labcex = 0.6,
          lwd = 0.5, col = "grey10", add = TRUE)
  contour(s$mids[[1]], s$mids[[2]], x$quantile, levels = 0.99,
          drawlabels = FALSE, lwd = 2, col = "grey80", add = TRUE)
  contour(s$mids[[1]], s$mids[[2]], z, levels = x$mean, drawlabels = FALSE,
          lwd = 2, col = "#E8613C", add = TRUE)
  if (legend) {
    p <- if (x$p.value < 0.001) "P < 0.001" else paste0("P = ", signif(x$p.value, 2))
    graphics::legend("topleft", bty = "n", cex = 0.75,
      legend = c(as.expression(bquote(chi^2 == .(round(x$chi.sq, 2)))), p))
    at <- pretty(zlim); .colorbar(col, zlim, at[at >= zlim[1] & at <= zlim[2]], title)
  }
  invisible(z)
}
