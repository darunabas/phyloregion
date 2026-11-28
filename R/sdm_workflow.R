# Species distribution modelling workflow: cleaning, thinning, range polygons,
# dispersal rates, calibration areas, pseudo-occurrences, background points,
# model fitting and a batch runner. Developed from the GreenMaps pipeline.
#' @importFrom splines ns
NULL

# ------------------------------------------------------------------ helpers
.haversine <- function(lon1, lat1, lon2, lat2, R = 6371) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 +
    cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * R * asin(pmin(1, sqrt(a)))
}

.xy_vect <- function(x, coordHeaders = c("lon", "lat")) {
  xy <- unique(as.data.frame(x)[, coordHeaders])
  names(xy) <- c("lon", "lat")
  xy <- xy[complete.cases(xy), , drop = FALSE]
  list(xy = xy, v = terra::vect(xy, geom = c("lon", "lat"), crs = "EPSG:4326"))
}

.dissolve <- function(x) terra::aggregate(x, dissolve = TRUE)
.buf <- function(x, w) .dissolve(terra::buffer(x, width = w))

# first species name in a data.frame or SpatVector
.sp1 <- function(x) {
  s <- as.data.frame(x)$species
  if (is.null(s)) NA else s[1]
}

# ------------------------------------------------------------------ step 1: cleaning and thinning

#' Clean and thin species occurrence records
#'
#' \code{occ_clean} removes records that cannot be right: missing species
#' names or coordinates, coordinates outside the globe, (0, 0), longitude
#' equal to latitude, duplicates and, optionally, coordinates given with too
#' few decimals. \code{occ_thin} keeps one record per species per grid cell,
#' computing the cell from the coordinates (fast for millions of records, and
#' never duplicating records).
#'
#' @param x A data.frame with columns \code{species}, \code{lon} and \code{lat}.
#' @param digits Optional integer: drop records whose longitude or latitude has
#' fewer than \code{digits} decimals.
#' @param report Logical, print how many records were removed and why.
#' @param res Grid cell size in degrees (default 10 arc-minutes).
#' @param random Logical, keep a random record per cell (as
#' \code{dismo::gridSample}); otherwise the first one.
#' @param seed Optional random seed.
#' @return A data.frame with columns \code{species}, \code{lon}, \code{lat}.
#' \code{occ_clean} adds an attribute \code{removed} with the counts per reason.
#' @rdname occ_clean
#' @examples
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' d <- occ_clean(d)
#' nrow(occ_thin(d, res = 0.5, seed = 1))
#' @export
occ_clean <- function(x, digits = NULL, report = TRUE) {
  stopifnot(all(c("species", "lon", "lat") %in% names(x)))
  lon <- suppressWarnings(as.numeric(x$lon))
  lat <- suppressWarnings(as.numeric(x$lat))
  why <- character(nrow(x))
  flag <- function(bad, reason) why[why == "" & bad] <<- reason
  flag(is.na(lon) | is.na(lat) | is.na(x$species) | x$species == "", "missing")
  flag(abs(lat) > 90 | abs(lon) > 180, "outside the globe")
  flag(lon == 0 & lat == 0, "zero-zero")
  flag(lon == lat, "lon equals lat")
  if (!is.null(digits)) flag(.ndec(lon) < digits | .ndec(lat) < digits, "low precision")
  flag(duplicated(paste(x$species, round(lon, 6), round(lat, 6))), "duplicate")
  keep <- why == ""
  if (report) .clean_report(why, keep)
  out <- data.frame(species = x$species[keep], lon = lon[keep], lat = lat[keep])
  attr(out, "removed") <- table(why[!keep])
  out
}

# number of decimals
.ndec <- function(v) {
  v <- format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  nchar(sub("^[^.]*\\.?", "", v))
}

.clean_report <- function(why, keep) {
  message(sprintf("occ_clean: kept %d of %d records", sum(keep), length(keep)))
  n <- table(why[!keep])
  if (length(n)) message(paste(names(n), n, sep = ": ", collapse = "; "))
}

#' @rdname occ_clean
#' @export
occ_thin <- function(x, res = 10 / 60, random = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  col <- floor((pmin(x$lon, 180 - 1e-9) + 180) / res)
  row <- floor((90 - pmax(x$lat, -90 + 1e-9)) / res)
  key <- paste(x$species, col + row * round(360 / res))
  o <- if (random) sample(nrow(x)) else seq_len(nrow(x))
  x[sort(o[!duplicated(key[o])]), , drop = FALSE]
}

# ------------------------------------------------------------------ step 2: range polygons

# Alpha-convex hull, as alphahull::ahull: grow each point into a disc of
# radius alpha, merge the discs and shrink back by alpha. As in rangeBuilder's
# ah2sf, every ring (holes too) is its own polygon; lone points and pairs
# leave no area and are dropped.
.ahull_rings <- function(xy, alpha, quadsegs = 180) {
  v <- terra::vect(as.matrix(xy), crs = "")
  h <- .dissolve(terra::buffer(v, width = alpha, quadsegs = quadsegs))
  h <- terra::buffer(h, width = -alpha * (1 + 1e-4), quadsegs = quadsegs)
  if (!nrow(h)) return(NULL)
  g <- terra::geom(terra::disagg(h))
  if (!nrow(g)) return(NULL)
  g <- as.data.frame(g)
  r <- split(g, paste(g$geom, g$part, g$hole))
  r <- lapply(r, function(z) cbind(z$x, z$y))
  r <- r[vapply(r, nrow, 0) >= 4]
  if (!length(r)) return(NULL)
  r <- terra::vect(r, type = "polygons", crs = "")
  a <- suppressWarnings(terra::expanse(r, transform = FALSE))  # planar degrees
  r <- r[a > 1e-6 * alpha^2]
  if (nrow(r)) r else NULL
}

# buffer in Equal Earth meters, back to lon/lat
.eq_buffer <- function(h, buff) {
  h <- terra::buffer(terra::project(h, "+proj=eqearth"), width = buff)
  terra::project(h, "EPSG:4326")
}

#' World land polygon
#'
#' Land polygons from Natural Earth (1:50 million, public domain), the same
#' layer \code{rangeBuilder} uses to clip hulls to the coast. Used by
#' \code{\link{dynamic_alphahull}} when no \code{land} is given, and can be
#' passed to \code{land} in \code{\link{occ_range}} and
#' \code{\link{sdm_batch}}.
#'
#' @return A SpatVector with one dissolved land polygon (EPSG:4326).
#' @source \url{https://www.naturalearthdata.com}
#' @examples
#' w <- world_land()
#' w
#' @export
world_land <- function() {
  terra::unwrap(readRDS(system.file("extdata/land.rds", package = "phyloregion")))
}

#' Dynamic alpha hull range polygon
#'
#' A terra and base R version of \code{rangeBuilder::getDynamicAlphaHull},
#' with the same arguments, defaults and choice of alpha. The hull is the
#' alpha-convex hull of \code{alphahull::ahull}: the region left after
#' removing every disc of radius alpha (in degrees) that holds no point, so
#' its edges bend inward between points and outward around points on the rim.
#' Alpha starts at \code{initialAlpha} and rises by \code{alphaIncrement}
#' until the hull has at most \code{partCount} pieces and holds at least
#' \code{fraction} of the points. As in rangeBuilder, the first alpha is
#' tested on the raw hull, later ones on the hull buffered by \code{buff}
#' meters (in Equal Earth), each ring counts as a piece, and a point counts
#' once for each ring that holds it. Past \code{alphaCap} it falls back to a
#' buffered convex hull (alpha \code{"MCH"}).
#'
#' The polygon is the true alpha hull, so it can differ from rangeBuilder's.
#' When rangeBuilder joins the arcs of \code{alphahull::ahull} into a
#' polygon, it drops an arc wherever the chain of arcs breaks and closes the
#' ring with a straight line; here every arc is kept.
#'
#' @param x A data.frame with coordinate columns named in \code{coordHeaders}.
#' @param fraction Minimum share of points inside the hull.
#' @param partCount Maximum number of pieces.
#' @param buff Buffer around the hull, in meters.
#' @param initialAlpha First alpha tried (degrees).
#' @param coordHeaders Names of the longitude and latitude columns.
#' @param clipToCoast \code{"no"}, \code{"terrestrial"} (keep land) or
#' \code{"aquatic"} (keep water).
#' @param alphaIncrement Step by which alpha is raised.
#' @param verbose Logical, report each alpha tried.
#' @param alphaCap Largest alpha tried before the convex hull fallback.
#' @param land A SpatVector of land polygons, used by \code{clipToCoast}.
#' Defaults to \code{\link{world_land}()}.
#' @return A list as in rangeBuilder: \code{[[1]]} the hull (SpatVector,
#' dissolved), \code{alpha} the alpha used (e.g. \code{"alpha5"} or
#' \code{"alphaMCH"}), plus \code{inside} (share of points in the hull, as
#' rangeBuilder counts it) and \code{parts}.
#' @references Rabosky, D.L. et al. (2016) Minimal effects of latitude on
#' present-day speciation rates in New World birds. \emph{Proceedings of the
#' Royal Society B} \strong{283}: 20160398.
#' @examples
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' h <- dynamic_alphahull(d, coordHeaders = c("lon", "lat"), clipToCoast = "no",
#'                        buff = 30000)
#' h$alpha
#' @export
dynamic_alphahull <- function(x, fraction = 0.95, partCount = 3, buff = 10000,
                              initialAlpha = 3,
                              coordHeaders = c("Longitude", "Latitude"),
                              clipToCoast = "terrestrial", alphaIncrement = 1,
                              verbose = FALSE, alphaCap = 400, land = NULL) {
  clipToCoast <- match.arg(clipToCoast, c("no", "terrestrial", "aquatic"))
  if (clipToCoast != "no" && is.null(land)) land <- world_land()
  p <- .xy_vect(x, coordHeaders)
  if (nrow(p$xy) < 3) stop("This function requires a minimum of 3 unique coordinates (after removal of duplicates).")
  h <- .first_hull(p$xy, initialAlpha, alphaIncrement, alphaCap)
  if (!is.null(h$hull)) h <- .grow_hull(h, p, fraction, partCount, buff,
                                        alphaIncrement, alphaCap, verbose)
  if (is.null(h$hull)) h <- list(hull = .eq_buffer(terra::convHull(p$v), buff),
                                 alpha = "MCH", pin = 1, buffered = TRUE)
  parts <- nrow(h$hull)
  hull <- if (h$buffered) h$hull else .eq_buffer(h$hull, buff)
  hull <- .clip_coast(.dissolve(hull), clipToCoast, land)
  list(hull, alpha = paste0("alpha", h$alpha), inside = h$pin, parts = parts)
}

# smallest alpha that gives a hull
.first_hull <- function(xy, alpha, inc, cap) {
  hull <- .ahull_rings(xy, alpha)
  while (is.null(hull)) {
    alpha <- alpha + inc
    if (alpha > cap) return(list(hull = NULL))
    hull <- .ahull_rings(xy, alpha)
  }
  list(hull = hull, alpha = alpha, buffered = FALSE)
}

# raise alpha until the hull has few enough pieces and holds enough points
.grow_hull <- function(h, p, fraction, partCount, buff, inc, cap, verbose) {
  n <- nrow(p$xy)
  pts <- terra::vect(as.matrix(p$xy), crs = "")
  edge <- terra::buffer(h$hull, width = h$alpha * 1e-3)  # points on the edge count
  h$pin <- sum(terra::relate(pts, edge, "intersects")) / n
  terra::crs(h$hull) <- "EPSG:4326"
  while (nrow(h$hull) > partCount || h$pin < fraction) {
    h$alpha <- h$alpha + inc
    if (verbose) message("alpha: ", h$alpha)
    if (h$alpha > cap) return(list(hull = NULL))
    a <- .ahull_rings(p$xy, h$alpha)
    if (is.null(a)) next
    terra::crs(a) <- "EPSG:4326"
    h$hull <- .eq_buffer(a, buff)
    h$buffered <- TRUE
    h$pin <- sum(terra::relate(p$v, h$hull, "intersects")) / n
  }
  h
}

.clip_coast <- function(hull, how, land) {
  if (how == "no") return(hull)
  land <- .dissolve(land)
  if (how == "terrestrial") .dissolve(terra::intersect(hull, land))
  else terra::erase(hull, land)
}

.voronoi_range <- function(v, width = 30000, reach = 2) {
  vo <- terra::voronoi(v)
  box <- terra::as.polygons(terra::ext(vo), crs = terra::crs(vo))
  vo <- vo[!terra::relate(vo, terra::as.lines(box), "intersects"), ]  # drop open cells
  if (!nrow(vo)) return(NULL)
  d <- as.matrix(terra::distance(v))
  diag(d) <- Inf
  r <- max(width, reach * median(apply(d, 1, min)))
  .buf(terra::intersect(vo, .buf(v, r)), width)
}

#' Range polygon from occurrence points
#'
#' Tries a dynamic alpha hull (\code{\link{dynamic_alphahull}}); if that fails
#' or falls back to a convex hull,
#' a Voronoi range (one cell per point, open edge cells dropped, cells limited
#' to \code{voronoi_reach} times the median spacing of neighboring points,
#' buffered by \code{voronoi_width}); with fewer than \code{min_points} points,
#' a buffer around the points. Optionally clipped to land and to the species'
#' native regions.
#'
#' @param x A data.frame with \code{species} and coordinate columns.
#' @param method \code{"alpha"} (alpha hull, then Voronoi) or \code{"voronoi"}.
#' @param coordHeaders Names of the longitude and latitude columns.
#' @param min_points Below this many unique points, use a point buffer.
#' @param small_buff Point-buffer width in meters.
#' @param voronoi_width,voronoi_reach Voronoi buffer (m) and reach (multiple of
#' the median nearest-neighbor distance).
#' @param land Optional SpatVector to clip to the coast.
#' @param native Optional SpatVector of native regions (e.g. WCVP level 3).
#' @param ... Passed to \code{\link{dynamic_alphahull}}.
#' @return A SpatVector with attributes \code{species}, \code{method} and, for
#' alpha hulls, \code{alpha}, \code{inside} and \code{parts}.
#' @examples
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' r <- occ_range(d, initialAlpha = 2)
#' r$method
#' @export
occ_range <- function(x, method = c("alpha", "voronoi"), coordHeaders = c("lon", "lat"),
                      min_points = 5, small_buff = 50000, voronoi_width = 30000,
                      voronoi_reach = 2, land = NULL, native = NULL, ...) {
  method <- match.arg(method)
  p <- .xy_vect(x, coordHeaders)
  r <- NULL
  if (nrow(p$xy) >= min_points) {
    if (method == "alpha") r <- .try_alpha(p$xy, ...)
    if (is.null(r)) r <- .try_voronoi(p$v, voronoi_width, voronoi_reach)
  }
  if (is.null(r)) r <- list(poly = .buf(p$v, small_buff), method = "point buffer")
  y <- r$poly
  if (!is.null(land)) y <- terra::intersect(y, .dissolve(land))
  if (!is.null(native)) y <- terra::intersect(y, .dissolve(native))
  y <- .dissolve(y)
  y$species <- .sp1(x)
  y$method <- r$method
  for (i in names(r$info)) y[[i]] <- r$info[[i]]
  y
}

.try_alpha <- function(xy, ...) {
  a <- utils::modifyList(list(clipToCoast = "no"), list(...))
  a <- c(list(xy, coordHeaders = c("lon", "lat")), a)
  h <- tryCatch(do.call(dynamic_alphahull, a), error = function(e) NULL)
  if (is.null(h) || h$alpha == "alphaMCH") return(NULL)  # convex hull: use Voronoi
  info <- list(alpha = as.numeric(sub("alpha", "", h$alpha)),
               inside = h$inside, parts = h$parts)
  list(poly = h[[1]], method = "alpha hull", info = info)
}

.try_voronoi <- function(v, width, reach) {
  y <- tryCatch(.voronoi_range(v, width, reach), error = function(e) NULL)
  if (is.null(y)) NULL else list(poly = y, method = "voronoi")
}

# ------------------------------------------------------------------ step 3: dispersal rate

.independent_tip_pairs <- function(phy) {
  phy <- reorder.phylo(phy, "postorder")
  nt <- Ntip(phy)
  E <- phy$edge
  free <- rep(NA_integer_, nt + phy$Nnode)
  free[seq_len(nt)] <- seq_len(nt)
  pairs <- list()
  for (node in unique(E[, 1])) {
    f <- free[E[E[, 1] == node, 2]]
    f <- f[!is.na(f)]
    while (length(f) >= 2) {
      pairs[[length(pairs) + 1]] <- f[1:2]
      f <- f[-(1:2)]
    }
    free[node] <- if (length(f)) f[1] else NA_integer_
  }
  do.call(rbind, pairs)
}

# log density of the angle between two lineages after spherical Brownian
# motion (tau = D t / R^2); planar (Rayleigh) density when tau is tiny
.sbm_logdens <- function(theta, tau, tol = 1e-10, max_terms = 2000, flat = 1e-3) {
  out <- numeric(length(theta))
  pl <- tau < flat
  out[pl] <- log(theta[pl]) - log(2 * tau[pl]) - theta[pl]^2 / (4 * tau[pl])
  if (any(!pl)) out[!pl] <- .sbm_legendre(theta[!pl], tau[!pl], tol, max_terms)
  out
}

# Legendre series
.sbm_legendre <- function(th, tt, tol, max_terms) {
  x <- cos(th)
  P0 <- rep(1, length(x))
  P1 <- x
  s <- 0.5 * P0 + 1.5 * exp(-2 * tt) * P1
  l <- 1
  repeat {
    P2 <- ((2 * l + 1) * x * P1 - l * P0) / (l + 1)
    l <- l + 1
    w <- exp(-l * (l + 1) * tt)
    s <- s + (2 * l + 1) / 2 * w * P2
    P0 <- P1
    P1 <- P2
    if (max(w) < tol || l >= max_terms) break
  }
  log(pmax(s * sin(th), 1e-300))
}

.expected_sbm_distance <- function(time, D, radius = 6371) {
  tau <- D * time / radius^2
  if (tau < 1e-3) return(sqrt(pi * D * time))
  f <- function(th) th * exp(.sbm_logdens(th, rep(tau, length(th))))
  radius * stats::integrate(f, 0, pi)$value
}

#' Dispersal rate from a phylogeny and range centers
#'
#' Estimates how fast lineages move across space by fitting a Brownian motion
#' of range centers ("tip coordinates") along a dated phylogeny, as
#' \code{castor::fit_sbm_const}, using independent sister-tip pairs and
#' maximum likelihood, then returns the expected distance moved in \code{time}
#' (default one year for trees in millions of years), as
#' \code{castor::expected_SBM_distance}. \code{rate_lookup} returns a species'
#' rate from a table, falling back to the genus mean.
#'
#' @param x A data.frame with \code{species}, \code{lon}, \code{lat}: one
#' range center per species.
#' @param phy A dated phylogeny (class \code{phylo}).
#' @param time Time step in tree units (1e-6 = one year for a tree in Myr).
#' @param radius Earth radius in km.
#' @param min_pairs Minimum number of independent pairs.
#' @param method \code{"sphere"} (spherical Brownian motion, castor's default)
#' or \code{"planar"} (closed form).
#' @param species Species name(s) to look up.
#' @param rates A data.frame of rates.
#' @param species_col,rate_col,genus_col Column names in \code{rates}.
#' @return \code{disp_rate}: named vector with \code{D} (diffusivity, km^2
#' per tree time unit), \code{rate} (km per \code{time}) and \code{n_pairs}.
#' \code{rate_lookup}: data.frame with \code{species}, \code{rate} and
#' \code{source} ("species", "genus" or "none").
#' @references Louca, S. (2021) Phylogeographic estimation and simulation of
#' global diffusive dispersal. \emph{Systematic Biology} \strong{70}: 340-359.
#' @examples
#' set.seed(1)
#' tr <- ape::rcoal(20)
#' xy <- data.frame(species = tr$tip.label, lon = runif(20, 0, 10), lat = runif(20, 0, 10))
#' disp_rate(xy, tr, method = "planar")
#' @rdname disp_rate
#' @export
disp_rate <- function(x, phy, time = 1e-6, radius = 6371, min_pairs = 2,
                      method = c("sphere", "planar")) {
  method <- match.arg(method)
  x <- x[x$species %in% phy$tip.label & complete.cases(x[, c("lon", "lat")]), ]
  x <- x[!duplicated(x$species), ]
  if (nrow(x) < 3) return(c(D = NA, rate = NA, n_pairs = 0))
  tr <- keep.tip(phy, x$species)
  x <- x[match(tr$tip.label, x$species), ]
  P <- .independent_tip_pairs(tr)
  np <- if (is.null(P)) 0 else nrow(P)
  if (np < min_pairs) return(c(D = NA, rate = NA, n_pairs = np))
  d <- .haversine(x$lon[P[, 1]], x$lat[P[, 1]], x$lon[P[, 2]], x$lat[P[, 2]], radius)
  t <- .pair_times(tr, P)
  k <- t > 0
  D <- .fit_D(d[k], t[k], radius, method)
  c(D = D, rate = .expected_sbm_distance(time, D, radius), n_pairs = sum(k))
}

# time separating each pair of tips
.pair_times <- function(tr, P) {
  nd <- node.depth.edgelength(tr)
  a <- nd[apply(P, 1, function(p) getMRCA(tr, p))]
  (nd[P[, 1]] - a) + (nd[P[, 2]] - a)
}

.fit_D <- function(d, t, radius, method) {
  D <- mean(d^2 / (4 * t))  # planar, closed form
  if (method == "planar") return(D)
  theta <- pmax(pmin(d / radius, pi - 1e-9), 1e-12)
  nll <- function(lD) -sum(.sbm_logdens(theta, exp(lD) * t / radius^2))
  exp(stats::optimize(nll, log(D) + c(-5, 12))$minimum)
}

#' @rdname disp_rate
#' @export
rate_lookup <- function(species, rates, species_col = "species",
                        rate_col = "av_D_kmpyr", genus_col = NULL) {
  r <- as.data.frame(rates)
  s0 <- gsub("_", " ", r[[species_col]])
  g0 <- if (is.null(genus_col)) sub(" .*", "", s0) else r[[genus_col]]
  sp <- tapply(r[[rate_col]], s0, mean, na.rm = TRUE)
  gn <- tapply(r[[rate_col]], g0, mean, na.rm = TRUE)
  s <- gsub("_", " ", species)
  y <- unname(sp[s])
  miss <- is.na(y)
  y[miss] <- unname(gn[sub(" .*", "", s[miss])])
  src <- ifelse(!miss, "species", ifelse(is.na(y), "none", "genus"))
  data.frame(species = s, rate = y, source = src)
}

# ------------------------------------------------------------------ step 4: calibration area

#' Dispersal-constrained calibration area
#'
#' Buffers a range polygon by the dispersal distance (\code{rate} km per year
#' times \code{years}) and keeps every landscape unit (e.g. WWF ecoregion) the
#' buffered range touches. With no \code{regions}, the buffered range itself is
#' returned.
#'
#' @param range A SpatVector range polygon (e.g. from \code{\link{occ_range}}).
#' @param rate Dispersal rate in km per year (e.g. from \code{\link{disp_rate}}
#' or \code{\link{rate_lookup}}).
#' @param years Number of years of dispersal (1 as in the GreenMaps pipeline).
#' @param min_width Minimum buffer width in meters.
#' @param regions Optional SpatVector of landscape units.
#' @param region_col Optional name of the column to keep from \code{regions}.
#' @param dissolve Logical, merge the selected units into one polygon.
#' @return A SpatVector; attribute \code{buffer_m} gives the buffer used.
#' @examples
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' r <- occ_range(d, initialAlpha = 2)
#' ca <- calib_area(r, rate = 5, years = 20)
#' @export
calib_area <- function(range, rate = NULL, years = 1, min_width = 0,
                       regions = NULL, region_col = NULL, dissolve = FALSE) {
  w <- if (is.null(rate) || is.na(rate)) 0 else rate * years * 1000
  w <- max(min_width, w)
  b <- if (w > 0) terra::buffer(range, width = w) else range
  b <- .dissolve(terra::makeValid(b))
  y <- if (is.null(regions)) b else .pick_regions(regions, b, region_col, dissolve)
  y$species <- .sp1(range)
  attr(y, "buffer_m") <- w
  y
}

.pick_regions <- function(regions, b, col, dissolve) {
  y <- regions[terra::relate(regions, b, "intersects")[, 1], ]
  if (!is.null(col)) y <- y[, col]
  if (dissolve) y <- .dissolve(y)
  y
}

# ------------------------------------------------------------------ step 5: pseudo-occurrences

# n points spread as evenly as possible (farthest-point sampling)
.spread_points <- function(xy, n) {
  m <- nrow(xy)
  if (m <= n) return(seq_len(m))
  if (n > m / 2) return(sort(sample.int(m, n)))  # would fill whole rows; sample instead
  dist_to <- function(j) .haversine(xy[, 1], xy[, 2], xy[j, 1], xy[j, 2])
  pick <- integer(n)
  pick[1] <- sample.int(m, 1)
  dmin <- dist_to(pick[1])
  for (i in 2:n) {
    mx <- which(dmin >= max(dmin) - 1e-9)
    pick[i] <- if (length(mx) > 1) mx[sample.int(length(mx), 1)] else mx
    dmin <- pmin(dmin, dist_to(pick[i]))
  }
  pick
}

#' Pseudo-occurrences from a range polygon
#'
#' Adds presence points drawn from the range for species with few records.
#' \code{mode = "topup"} keeps all real records and adds random points inside
#' the range up to a target set by range size (log10 km^2 + 1 at most 4: 50; 5:
#' 200; 6: 500; above: 1000). \code{mode = "fill"} turns the range into grid
#' cells (coarser if there are more than \code{max_cells}) and picks \code{n}
#' cells spread as evenly as possible. Every point is labeled \code{source =
#' "raw"} or \code{"pseudo"}; \code{\link{sdm_fit}} evaluates models on raw
#' records only.
#'
#' @param range A SpatVector range polygon.
#' @param x Optional data.frame of real records (\code{lon}, \code{lat}).
#' @param mode \code{"topup"} or \code{"fill"}.
#' @param n Number of points for \code{"fill"}.
#' @param template Optional SpatRaster grid (NA cells are skipped).
#' @param res Grid resolution in degrees when no template is given.
#' @param max_cells,coarsen Coarsen the grid by \code{coarsen} when the range
#' has more than \code{max_cells} cells.
#' @param targets,breaks Range-size classes for \code{"topup"}.
#' @param seed Optional random seed.
#' @return A data.frame with \code{species}, \code{lon}, \code{lat},
#' \code{source} and range information.
#' @examples
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' r <- occ_range(d, initialAlpha = 2)
#' p <- pseudo_occ(r, d, mode = "topup", seed = 1)
#' table(p$source)
#' @export
pseudo_occ <- function(range, x = NULL, mode = c("topup", "fill"), n = 500,
                       template = NULL, res = 10 / 60, max_cells = 9000, coarsen = 3,
                       targets = c(small = 50, medium = 200, large = 500, very_large = 1000),
                       breaks = c(small = 4, medium = 5, large = 6), seed = NULL) {
  mode <- match.arg(mode)
  if (!is.null(seed)) set.seed(seed)
  sp <- if (!is.null(range$species)) range$species[1]
        else if (!is.null(x)) x$species[1] else NA
  a <- sum(terra::expanse(range, unit = "km"))
  y <- if (mode == "topup") .topup(range, x, a, targets, breaks)
       else .fill(range, a, n, template, res, max_cells, coarsen)
  data.frame(species = sp, y)
}

# keep the real records, add random points up to a target set by range size
.topup <- function(range, x, a, targets, breaks) {
  raw <- if (is.null(x)) data.frame(lon = numeric(0), lat = numeric(0))
         else unique(as.data.frame(x)[, c("lon", "lat")])
  cls <- names(targets)[findInterval(log10(a + 1), breaks, left.open = TRUE) + 1]
  n <- unname(targets[cls])
  need <- max(0, n - nrow(raw))
  ps <- matrix(numeric(0), 0, 2)
  if (need > 0) ps <- terra::crds(terra::spatSample(.dissolve(range), size = need,
                                                    method = "random"))
  y <- rbind(data.frame(raw, source = rep("raw", nrow(raw))),
             data.frame(lon = ps[, 1], lat = ps[, 2], source = rep("pseudo", nrow(ps))))
  y$range_km2 <- a
  y$range_class <- cls
  y$n_target <- n
  y
}

# n grid cells of the range, spread as evenly as possible
.fill <- function(range, a, n, template, res, max_cells, coarsen) {
  tm <- if (is.null(template)) terra::rast(terra::ext(-180, 180, -90, 90), resolution = res,
                                           crs = "EPSG:4326")
        else template[[1]]
  cells <- terra::cells(tm, range, touches = TRUE)[, "cell"]
  if (length(cells) > max_cells) {  # coarsen; keep the template's values
    tm <- if (is.null(template)) terra::aggregate(terra::rast(tm), coarsen)
          else terra::aggregate(tm, coarsen, na.rm = TRUE)
    cells <- terra::cells(tm, range, touches = TRUE)[, "cell"]
  }
  if (!is.null(template)) cells <- cells[!is.na(terra::values(tm)[cells])]
  xy <- terra::xyFromCell(tm, unique(cells))
  k <- .spread_points(xy, n)
  y <- data.frame(lon = xy[k, 1], lat = xy[k, 2], source = "pseudo")
  y$range_km2 <- a
  y
}

# ------------------------------------------------------------------ step 6: background points

#' Background points in a calibration area
#'
#' Samples background cells inside the calibration area, only where every
#' predictor layer has a value, optionally weighted by a sampling-bias raster
#' (e.g. a kernel density of all records) and leaving out cells that hold
#' presences. With fewer valid cells than \code{n}, all cells are returned.
#'
#' @param calib Calibration area: SpatVector or SpatRaster.
#' @param template SpatRaster of predictors.
#' @param n Number of background points.
#' @param bias Optional SpatRaster of sampling bias used as weights.
#' @param exclude Optional data.frame (\code{lon}, \code{lat}) of presences
#' whose cells are left out.
#' @param power Exponent applied to the bias weights.
#' @param seed Optional random seed.
#' @return A data.frame with \code{lon}, \code{lat} and \code{weight}.
#' @examples
#' f <- system.file("ex/bio.tif", package = "predicts")
#' preds <- terra::rast(f)
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' r <- occ_range(d, initialAlpha = 2)
#' bg <- occ_background(r, preds, n = 1000, exclude = d, seed = 1)
#' nrow(bg)
#' @export
occ_background <- function(calib, template, n = 10000, bias = NULL, exclude = NULL,
                           power = 1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  tm <- terra::crop(template, terra::ext(calib), snap = "out")
  cells <- .bg_cells(calib, tm, exclude)
  w <- .bg_weights(bias, tm, cells, power)
  pick <- if (length(cells) <= n) cells else sample(cells, n, prob = w)
  xy <- terra::xyFromCell(tm, pick)
  data.frame(lon = xy[, 1], lat = xy[, 2],
             weight = if (is.null(w)) 1 else w[match(pick, cells)])
}

# cells in the calibration area with every predictor, minus presence cells
.bg_cells <- function(calib, tm, exclude) {
  ok <- !is.na(terra::app(tm, sum))
  ca <- if (inherits(calib, "SpatVector")) terra::rasterize(calib, tm[[1]], touches = TRUE)
        else terra::resample(calib, tm[[1]], method = "near")
  cells <- which(terra::values(ok & !is.na(ca), mat = FALSE) %in% TRUE)
  if (is.null(exclude)) return(cells)
  xy <- as.matrix(as.data.frame(exclude)[, c("lon", "lat")])
  setdiff(cells, terra::cellFromXY(tm, xy))
}

.bg_weights <- function(bias, tm, cells, power) {
  if (is.null(bias)) return(NULL)
  b <- terra::crop(bias, terra::ext(tm), snap = "out")
  b <- terra::resample(b, tm[[1]], method = "bilinear")
  w <- terra::values(b, mat = FALSE)[cells]^power
  w[!is.finite(w) | w < 0] <- 0
  if (sum(w) == 0) NULL else w
}

# ------------------------------------------------------------------ step 7: fit, evaluate, project

.auc <- function(p, a) {
  r <- rank(c(p, a))
  n1 <- length(p)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * length(a))
}

.best_threshold <- function(p, a) {
  t <- sort(unique(c(p, a)))
  sens <- vapply(t, function(z) mean(p >= z), 0)
  spec <- vapply(t, function(z) mean(a < z), 0)
  i <- which.max(sens + spec - 1)
  c(threshold = t[i], TSS = sens[i] + spec[i] - 1,
    sensitivity = sens[i], specificity = spec[i])
}

.boyce <- function(p, a, res = 100) {
  fit <- c(p, a)
  w <- (max(fit) - min(fit)) / 10
  st <- seq(min(fit), max(fit) - w, length.out = res)
  pe <- vapply(st, function(s) {
    ex <- mean(fit >= s & fit <= s + w)
    if (ex > 0) mean(p >= s & p <= s + w) / ex else NA
  }, 0)
  k <- is.finite(pe)
  if (sum(k) < 3) return(NA)
  round(cor(pe[k], st[k], method = "spearman"), 3)
}

# spatial blocks assigned at random to k folds
.blocks <- function(xy, k, block_deg) {
  b <- paste(floor(xy[, 1] / block_deg), floor(xy[, 2] / block_deg))
  u <- unique(b)
  f <- sample(rep_len(seq_len(k), length(u)))
  f[match(b, u)]
}

.glm_fit <- function(d, df = 2) {
  v <- setdiff(names(d), c("pa", "w"))
  nu <- vapply(v, function(i) length(unique(d[[i]])), 0)
  v <- v[nu > 1]  # drop layers constant here (e.g. no rangeland)
  nu <- nu[nu > 1]
  if (!length(v)) stop("all predictors are constant in the training data")
  term <- ifelse(nu > df + 2, paste0("splines::ns(", v, ", df = ", df, ")"), v)  # few values: linear
  f <- stats::as.formula(paste("pa ~", paste(term, collapse = " + ")))
  suppressWarnings(glm(f, family = stats::binomial(), data = d, weights = d$w))
}

.mx_fit <- function(d, beta, features = c("linear", "quadratic", "hinge")) {
  ft <- c("linear", "quadratic", "product", "threshold", "hinge")
  args <- c(paste0("betamultiplier=", beta), paste0(ft, "=", tolower(ft %in% features)),
            "responsecurves=false", "jackknife=false", "writeplotdata=false",
            "pictures=false", "autofeature=false")
  x <- d[, setdiff(names(d), c("pa", "w")), drop = FALSE]
  predicts::MaxEnt(x, d$pa, args = args, silent = TRUE)
}

.predict_pts <- function(m, newdata) {
  if (inherits(m, "glm")) predict(m, newdata, type = "response") else predict(m, newdata)
}

.predict_map <- function(m, env) {
  if (inherits(m, "glm")) terra::predict(env, m, type = "response", na.rm = TRUE)
  else predict(m, env)
}

#' Fit, evaluate and project a species distribution model
#'
#' Fits a logistic GLM (natural splines) and, if Java is available, MaxEnt to
#' presences against background points, evaluates them by spatial block
#' cross-validation on real records only, combines them into an AUC-weighted
#' ensemble and projects the ensemble to one or more sets of predictors
#' (e.g. periods). One threshold, chosen from the cross-validated predictions,
#' is applied to every projection, so range change is not created by
#' period-specific thresholds.
#'
#' @param occ data.frame of presences (\code{lon}, \code{lat}; optional
#' \code{source} = "raw"/"pseudo"; only raw records are used for evaluation).
#' @param bg data.frame of background points (\code{lon}, \code{lat}).
#' @param predictors SpatRaster used to fit the models.
#' @param project Named list of SpatRasters to project to (same layer names).
#' @param calib Optional SpatVector to mask projections.
#' @param algorithm Any of \code{"glm"} and \code{"maxent"}.
#' @param k Number of cross-validation folds.
#' @param block_deg Size of the spatial blocks in degrees.
#' @param betas MaxEnt regularization multipliers tried (tuned on the folds).
#' @param glm_df Degrees of freedom of the spline terms.
#' @param threshold Rule for the range map: \code{"maxTSS"} (the default;
#' maximizes sensitivity plus specificity, as in \code{\link{sdm}}),
#' \code{"sens95"} (keeps 95\% of real records inside), \code{"p10"} (10th
#' percentile of real records), or a number used as the cut-off. The cut-offs of
#' all three rules are returned in \code{thresholds}, so a range can be redrawn
#' with another rule without refitting.
#' @param seed Random seed.
#' @param reps Number of replicate fits, each with its own random folds and
#' seed (\code{seed}, \code{seed + 1}, ...). With \code{reps > 1} each fit is
#' cut at its own threshold and a cell is in the range if at least
#' \code{vote} fits predict it, as in the GreenMaps production runs (3 fits,
#' 2 votes).
#' @param vote Number of fits that must predict a cell; defaults to a
#' majority (2 of 3).
#' @return A list: \code{evaluation} (AUC, TSS at the best threshold, Boyce,
#' per algorithm and for the ensemble, and the range threshold),
#' \code{thresholds} (ensemble cut-off under each rule), \code{maps}
#' (per projection: \code{suitability} layers and \code{range}),
#' \code{models}, \code{beta} and \code{n}. With \code{reps > 1},
#' \code{evaluation} has a \code{rep} column, \code{thresholds} has one row
#' per fit, \code{suitability} is the mean across fits, \code{range} is the
#' vote, and \code{fits} holds each fit.
#' @references Hirzel, A.H. et al. (2006) Evaluating the ability of habitat
#' suitability models to predict species presences. \emph{Ecological Modelling}
#' \strong{199}: 142-152.
#' @examples
#' \donttest{
#' f <- system.file("ex/bio.tif", package = "predicts")
#' preds <- terra::rast(f)[[c("bio1", "bio12")]]
#' d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
#' names(d) <- c("species", "lon", "lat")
#' r <- occ_range(d, initialAlpha = 2)
#' bg <- occ_background(terra::buffer(r, 300000), preds, n = 2000, exclude = d, seed = 1)
#' m <- sdm_fit(d, bg, preds, algorithm = "glm")
#' m$evaluation
#' }
#' @export
sdm_fit <- function(occ, bg, predictors, project = list(present = predictors), calib = NULL,
                    algorithm = c("glm", "maxent"), k = 5, block_deg = 1,
                    betas = c(0.5, 1, 2, 5, 10, 20, 40), glm_df = 2,
                    threshold = c("maxTSS", "sens95", "p10"), seed = 1, reps = 1,
                    vote = floor(reps / 2) + 1) {
  if (reps > 1) return(.sdm_vote(match.call(), reps, vote, seed, parent.frame()))
  threshold <- .check_threshold(threshold)
  set.seed(seed)
  algorithm <- .check_algorithm(algorithm)
  s <- .sdm_data(occ, bg, predictors)
  fold <- .blocks(s$xy, k, block_deg)
  beta <- if ("maxent" %in% algorithm) .tune_beta(s, fold, k, betas) else NA
  oof <- .sdm_cv(s$d, fold, k, algorithm, glm_df, beta)
  ok <- is.finite(rowSums(oof))
  P <- s$raw & ok
  A <- s$d$pa == 0 & ok
  ev <- do.call(rbind, lapply(algorithm, function(a) .sdm_eval(a, oof[P, a], oof[A, a])))
  wts <- pmax(ev$AUC - 0.5, 1e-6)
  wts <- wts / sum(wts)
  names(wts) <- algorithm
  ens <- as.vector(oof[, algorithm, drop = FALSE] %*% wts)
  ths <- .thresholds(ens[P], ens[A])
  cut <- if (is.numeric(threshold)) threshold else ths[[threshold]]
  ev <- rbind(ev, .sdm_eval("ensemble", ens[P], ens[A]))
  ev$range_threshold <- c(rep(NA, nrow(ev) - 1), cut)
  ev$rule <- c(rep(NA, nrow(ev) - 1), if (is.numeric(threshold)) "value" else threshold)
  fit <- .sdm_models(s$d, algorithm, glm_df, beta)
  maps <- lapply(project, .sdm_map, fit = fit, wts = wts, cut = cut, calib = calib)
  list(evaluation = ev, thresholds = ths, oof = list(presence = ens[P], background = ens[A]),
       beta = beta, maps = maps, models = fit, n = s$n)
}

# refit with seeds seed, seed + 1, ...; a cell is range if >= vote fits say so
.sdm_vote <- function(cl, reps, vote, seed, env) {
  if (vote < 1 || vote > reps) stop("vote must be between 1 and reps")
  cl[[1]] <- quote(sdm_fit)
  cl$reps <- 1
  cl$vote <- NULL
  fits <- lapply(seq_len(reps), function(i) {
    cl$seed <- seed + i - 1
    eval(cl, env)
  })
  maps <- lapply(names(fits[[1]]$maps), function(k) {
    s <- lapply(fits, function(f) f$maps[[k]]$suitability)
    r <- Reduce(`+`, lapply(fits, function(f) f$maps[[k]]$range))
    list(suitability = Reduce(`+`, s) / reps, range = r >= vote, votes = r)
  })
  names(maps) <- names(fits[[1]]$maps)
  ev <- do.call(rbind, lapply(seq_len(reps), function(i) cbind(rep = i, fits[[i]]$evaluation)))
  list(evaluation = ev, thresholds = do.call(rbind, lapply(fits, `[[`, "thresholds")),
       beta = sapply(fits, `[[`, "beta"), maps = maps, vote = vote, n = fits[[1]]$n,
       fits = fits)
}

.check_threshold <- function(threshold) {
  if (!is.numeric(threshold)) return(match.arg(threshold, c("maxTSS", "sens95", "p10")))
  if (length(threshold) != 1 || threshold <= 0 || threshold >= 1)
    stop("a numeric threshold must be one value between 0 and 1")
  threshold
}

.check_algorithm <- function(algorithm) {
  algorithm <- intersect(algorithm, c("glm", "maxent"))
  if ("maxent" %in% algorithm && !.has_maxent()) {
    algorithm <- setdiff(algorithm, "maxent")
    message("MaxEnt (Java) is not available; fitting the GLM only")
  }
  if (!length(algorithm)) stop("no algorithm available")
  algorithm
}

.has_maxent <- function() {
  ok <- tryCatch(suppressMessages(predicts::MaxEnt(silent = TRUE)), error = function(e) FALSE)
  isTRUE(ok)
}

# presence and background table with predictor values
.sdm_data <- function(occ, bg, predictors) {
  occ <- as.data.frame(occ)
  if (is.null(occ$source)) occ$source <- "raw"
  xp <- terra::extract(predictors, as.matrix(occ[, c("lon", "lat")]))
  xb <- terra::extract(predictors, as.matrix(bg[, c("lon", "lat")]))
  kp <- complete.cases(xp)
  kb <- complete.cases(xb)
  occ <- occ[kp, ]
  bg <- bg[kb, ]
  xp <- xp[kp, , drop = FALSE]
  xb <- xb[kb, , drop = FALSE]
  if (sum(occ$source == "raw") < 3) stop("fewer than 3 real records with predictor values")
  d <- data.frame(pa = c(rep(1, nrow(xp)), rep(0, nrow(xb))), rbind(xp, xb))
  d$w <- ifelse(d$pa == 1, 1, nrow(xp) / nrow(xb))
  xy <- rbind(as.matrix(occ[, c("lon", "lat")]), as.matrix(bg[, c("lon", "lat")]))
  raw <- c(occ$source == "raw", rep(FALSE, nrow(xb)))
  n <- c(raw = sum(occ$source == "raw"), pseudo = sum(occ$source != "raw"),
         background = nrow(xb))
  list(d = d, xy = xy, raw = raw, n = n)
}

# MaxEnt regularization with the best mean AUC across folds
.tune_beta <- function(s, fold, k, betas) {
  auc <- function(i, b) {
    te <- fold == i
    if (!any(te & s$raw) || !any(te & s$d$pa == 0)) return(NA_real_)
    p <- .predict_pts(.mx_fit(s$d[!te, ], b), s$d[te, ])
    .auc(p[s$raw[te]], p[s$d$pa[te] == 0])
  }
  sc <- vapply(betas, function(b) mean(vapply(seq_len(k), auc, 0, b = b), na.rm = TRUE), 0)
  betas[which.max(sc)]
}

.sdm_models <- function(d, algorithm, df, beta) {
  fit <- list()
  if ("glm" %in% algorithm) fit$glm <- .glm_fit(d, df)
  if ("maxent" %in% algorithm) fit$maxent <- .mx_fit(d, beta)
  fit
}

# out-of-fold predictions
.sdm_cv <- function(d, fold, k, algorithm, df, beta) {
  oof <- matrix(NA_real_, nrow(d), length(algorithm), dimnames = list(NULL, algorithm))
  for (i in seq_len(k)) {
    te <- fold == i
    if (!any(te)) next
    fit <- .sdm_models(d[!te, ], algorithm, df, beta)
    for (a in names(fit)) oof[te, a] <- .predict_pts(fit[[a]], d[te, ])
  }
  oof
}

.sdm_eval <- function(a, p, b) {
  th <- .best_threshold(p, b)
  data.frame(algorithm = a, AUC = .auc(p, b), TSS = th[["TSS"]],
             threshold = th[["threshold"]], boyce = .boyce(p, b))
}

.thresholds <- function(p, a) {
  c(maxTSS = .best_threshold(p, a)[["threshold"]],
    sens95 = quantile(p, 0.05, names = FALSE),
    p10 = quantile(p, 0.10, names = FALSE))
}

.sdm_map <- function(env, fit, wts, cut, calib) {
  if (!is.null(calib)) env <- terra::mask(terra::crop(env, calib, snap = "out"), calib)
  s <- terra::rast(lapply(names(wts), function(a) .predict_map(fit[[a]], env)))
  names(s) <- names(wts)
  e <- sum(s * wts)
  names(e) <- "ensemble"
  list(suitability = c(s, e), range = e >= cut)
}

# ------------------------------------------------------------------ step 8: batch runner

#' Run the distribution-modelling workflow for many species
#'
#' For each species: clean and thin records, build the range
#' (\code{\link{occ_range}}), the calibration area (\code{\link{calib_area}}),
#' pseudo-occurrences (\code{\link{pseudo_occ}}), background points
#' (\code{\link{occ_background}}) and the model (\code{\link{sdm_fit}}), and
#' write the results to one folder per species. Species already finished are
#' skipped, so an interrupted run can be restarted; errors are logged and do
#' not stop the run.
#'
#' @param occ data.frame with \code{species}, \code{lon}, \code{lat}.
#' @param predictors SpatRaster of predictors used to fit the models.
#' @param outdir Output folder.
#' @param project Named list of SpatRasters to project to.
#' @param rates Optional table of dispersal rates (see \code{\link{rate_lookup}}).
#' @param years Years of dispersal for the calibration area.
#' @param regions,region_col Optional landscape units for the calibration area.
#' @param native Optional SpatVector, or a function of the species name that
#' returns one, of native regions.
#' @param land Optional SpatVector of land to clip ranges to the coast.
#' @param bias Optional sampling-bias SpatRaster for the background.
#' @param thin_res Thinning resolution in degrees.
#' @param pseudo \code{"topup"}, \code{"fill"} or \code{"none"}.
#' @param n_background Number of background points.
#' @param min_records Minimum number of records after thinning.
#' @param cores Number of cores (parallel::mclapply; 1 on Windows).
#' @param overwrite Logical, refit finished species.
#' @param ... Passed to \code{\link{sdm_fit}}.
#' @return A data.frame log (species, status, step, message), also appended to
#' \code{log.csv} in \code{outdir}.
#' @export
sdm_batch <- function(occ, predictors, outdir, project = list(present = predictors),
                      rates = NULL, years = 1, regions = NULL, region_col = NULL,
                      native = NULL, land = NULL, bias = NULL, thin_res = 10 / 60,
                      pseudo = c("topup", "fill", "none"), n_background = 10000,
                      min_records = 3, cores = 1, overwrite = FALSE, ...) {
  pseudo <- match.arg(pseudo)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  occ <- occ_thin(occ_clean(occ, report = FALSE), res = thin_res, seed = 1)
  spp <- split(occ, occ$species)
  o <- list(predictors = predictors, project = project, rates = rates, years = years,
            regions = regions, region_col = region_col, native = native, land = land,
            bias = bias, pseudo = pseudo, n_background = n_background,
            min_records = min_records, fit_args = list(...))
  one <- function(sp) .sdm_species(sp, spp[[sp]], file.path(outdir, .slug(sp)), o, overwrite)
  parallel <- cores > 1 && .Platform$OS.type != "windows"
  res <- if (parallel) parallel::mclapply(names(spp), one, mc.cores = cores)
         else lapply(names(spp), one)
  log <- do.call(rbind, res)
  .append_log(log, file.path(outdir, "log.csv"))
  log
}

.slug <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

.log_row <- function(sp, status, step = "", msg = "") {
  data.frame(species = sp, status = status, step = step, message = msg)
}

.append_log <- function(log, f) {
  old <- if (file.exists(f)) utils::read.csv(f) else NULL
  utils::write.csv(rbind(old, cbind(time = format(Sys.time()), log)), f, row.names = FALSE)
}

# all steps for one species, written to folder d
.sdm_species <- function(sp, x, d, o, overwrite) {
  if (!overwrite && file.exists(file.path(d, "evaluation.csv"))) return(.log_row(sp, "skipped"))
  t0 <- Sys.time()
  step <- "start"
  out <- function(f) file.path(d, f)
  tryCatch({
    dir.create(d, showWarnings = FALSE)
    if (nrow(x) < o$min_records)
      stop("fewer than ", o$min_records, " records after cleaning and thinning")
    step <- "range"
    nat <- if (is.function(o$native)) o$native(sp) else o$native
    rng <- occ_range(x, land = o$land, native = nat)
    terra::writeVector(rng, out("range.gpkg"), overwrite = TRUE)
    step <- "calibration"
    rate <- if (is.null(o$rates)) NA else rate_lookup(sp, o$rates)$rate
    ca <- calib_area(rng, rate = rate, years = o$years, regions = o$regions,
                     region_col = o$region_col)
    terra::writeVector(ca, out("calibration.gpkg"), overwrite = TRUE)
    step <- "points"
    pts <- if (o$pseudo == "none") data.frame(species = sp, x[, c("lon", "lat")], source = "raw")
           else pseudo_occ(rng, x, mode = o$pseudo, seed = 1)
    utils::write.csv(pts, out("points.csv"), row.names = FALSE)
    step <- "background"
    bg <- occ_background(ca, o$predictors, n = o$n_background, bias = o$bias,
                         exclude = pts, seed = 1)
    utils::write.csv(bg, out("background.csv"), row.names = FALSE)
    step <- "model"
    .write_species(.fit_species(pts, bg, ca, o), sp, d)
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    .log_row(sp, "done", msg = sprintf("%.0f s", secs))
  }, error = function(e) .log_row(sp, "error", step, conditionMessage(e)))
}

.fit_species <- function(pts, bg, ca, o) {
  pc <- lapply(o$project, function(r) terra::crop(r, ca, snap = "out"))
  env <- terra::crop(o$predictors, ca, snap = "out")
  do.call(sdm_fit, c(list(pts, bg, env, project = pc, calib = ca), o$fit_args))
}

.write_species <- function(m, sp, d) {
  for (k in names(m$maps)) {
    f <- function(x) file.path(d, paste0(x, "_", k, ".tif"))
    terra::writeRaster(m$maps[[k]]$suitability[["ensemble"]], f("suitability"), overwrite = TRUE)
    terra::writeRaster(m$maps[[k]]$range, f("range"), overwrite = TRUE, datatype = "INT1U")
  }
  ev <- m$evaluation
  ev$species <- sp
  ev$n_raw <- m$n[["raw"]]
  ev$n_pseudo <- m$n[["pseudo"]]
  ev$beta <- if (is.null(ev$rep)) m$beta else m$beta[ev$rep]
  utils::write.csv(ev, file.path(d, "evaluation.csv"), row.names = FALSE)
}
