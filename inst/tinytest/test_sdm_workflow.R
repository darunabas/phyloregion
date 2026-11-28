## SDM workflow: checks against the worked examples (Bradypus from predicts; small synthetic cases)
library(phyloregion)
d <- read.csv(system.file("ex/bradypus.csv", package = "predicts"))
names(d) <- c("species", "lon", "lat")

## occ_clean: catches impossible records and duplicates
bad <- rbind(d[1:3, ], data.frame(species = "Bradypus variegatus", lon = c(0, 200, 5, NA, d$lon[1]), lat = c(0, 10, 5, 3, d$lat[1])))
cl <- suppressMessages(occ_clean(bad))
expect_equal(nrow(cl), 3)
expect_equal(sort(names(attr(cl, "removed"))), sort(c("duplicate", "lon equals lat", "missing", "outside the globe", "zero-zero")))

## occ_thin: one point per cell, never more points than it was given, no duplicates
small <- d[1:30, ]
th <- occ_thin(small, res = 10 / 60, seed = 1)
expect_true(nrow(th) <= 30)
expect_equal(nrow(th), nrow(unique(th[, c("lon", "lat")])))
expect_equal(nrow(occ_thin(d, res = 0.5, seed = 1)), 94)

## dynamic_alphahull: rangeBuilder-style arguments, meets fraction and partCount
h <- dynamic_alphahull(d, coordHeaders = c("lon", "lat"), clipToCoast = "no", buff = 30000)
expect_true(h$inside >= 0.95)
expect_true(h$parts <= 3)
expect_equal(h$alpha, "alpha5")                      # same alpha as rangeBuilder::getDynamicAlphaHull on Bradypus
expect_equal(round(sum(terra::expanse(h[[1]], unit = "km")) / 1e6, 1), 3.5)   # rangeBuilder: 3.50 million km2
expect_error(dynamic_alphahull(d[1:2, ], coordHeaders = c("lon", "lat"), clipToCoast = "no"))

## occ_range: alpha hull by default, Voronoi on request, point buffer for few points
r <- occ_range(d, initialAlpha = 2)
expect_equal(r$method, "alpha hull")
expect_equal(occ_range(d, method = "voronoi")$method, "voronoi")
expect_equal(occ_range(d[1:3, ])$method, "point buffer")

## disp_rate: planar estimate equals the closed form; spherical close to planar for nearby tips
set.seed(1)
tr <- ape::rcoal(30); tr$edge.length <- tr$edge.length * 10
xy <- data.frame(species = tr$tip.label, lon = runif(30, 0, 2), lat = runif(30, 0, 2))
pl <- disp_rate(xy, tr, method = "planar"); sp <- disp_rate(xy, tr, method = "sphere")
expect_true(pl[["n_pairs"]] >= 10)
expect_equal(sp[["D"]] / pl[["D"]], 1, tolerance = 0.05)
expect_equal(pl[["rate"]], sqrt(pi * pl[["D"]] * 1e-6))
rt <- rate_lookup(c("Aus bus", "Aus cus", "Xus yus"), data.frame(species = c("Aus_bus", "Aus_dus"), av_D_kmpyr = c(2, 4)))
expect_equal(rt$rate, c(2, 3, NA))
expect_equal(rt$source, c("species", "genus", "none"))

## calib_area: buffer by rate x years; regions selected by touch
ca <- calib_area(r, rate = 5, years = 20)
expect_equal(attr(ca, "buffer_m"), 1e5)
expect_true(sum(terra::expanse(ca)) > sum(terra::expanse(r)))

## pseudo_occ: top-up reaches the range-class target; fill gives n unique points
p <- pseudo_occ(r, d, mode = "topup", seed = 1)
expect_equal(nrow(p), p$n_target[1])
expect_equal(sum(p$source == "raw"), nrow(unique(d[, c("lon", "lat")])))
f <- pseudo_occ(r, mode = "fill", n = 200, seed = 1)
expect_equal(nrow(f), 200); expect_equal(nrow(unique(f[, c("lon", "lat")])), 200)

## occ_background: only cells with all predictors, never presence cells
preds <- terra::rast(system.file("ex/bio.tif", package = "predicts"))[[c("bio1", "bio12")]]
bg <- occ_background(terra::buffer(r, 300000), preds, n = 2000, exclude = d, seed = 1)
expect_equal(nrow(bg), 2000)
expect_true(all(stats::complete.cases(terra::extract(preds, as.matrix(bg[, 1:2])))))
expect_false(any(terra::cellFromXY(preds, as.matrix(bg[, 1:2])) %in% terra::cellFromXY(preds, as.matrix(d[, 2:3]))))

## sdm_fit (GLM only, so no Java needed): sensible evaluation and threshold rules
m <- suppressMessages(sdm_fit(d, bg, preds, algorithm = "glm", k = 4))
ev <- m$evaluation
expect_true(all(ev$AUC > 0.5 & ev$AUC <= 1))
expect_true(all(ev$TSS > 0 & ev$TSS <= 1))
expect_equal(ev$rule[nrow(ev)], "maxTSS")
expect_equal(ev$range_threshold[nrow(ev)], ev$threshold[nrow(ev)])
th <- m$thresholds
expect_equal(names(th), c("maxTSS", "sens95", "p10"))
expect_true(mean(m$oof$presence >= th[["sens95"]]) >= 0.94)
expect_true(th[["sens95"]] <= th[["p10"]])
m2 <- suppressMessages(sdm_fit(d, bg, preds, algorithm = "glm", k = 4, threshold = "sens95"))
expect_equal(m2$evaluation$range_threshold[nrow(ev)], th[["sens95"]])
expect_true(terra::global(m2$maps$present$range, "sum", na.rm = TRUE)[1, 1] >=
            terra::global(m$maps$present$range, "sum", na.rm = TRUE)[1, 1] || th[["maxTSS"]] < th[["sens95"]])
m3 <- suppressMessages(sdm_fit(d, bg, preds, algorithm = "glm", k = 4, threshold = 0.4))
expect_equal(m3$evaluation$rule[nrow(ev)], "value")
expect_error(sdm_fit(d, bg, preds, algorithm = "glm", threshold = 2))
expect_true(inherits(m$maps$present$range, "SpatRaster"))

## sdm_fit GLM: a predictor that is constant (or nearly so) in the data does not break the spline fit
dd <- data.frame(pa = rep(c(1, 0), c(30, 100)), a = c(rnorm(30, 1), rnorm(100)), z = 0, b = rep(c(0, 1), 65))
dd$w <- ifelse(dd$pa == 1, 1, 30 / 100)
m0 <- phyloregion:::.glm_fit(dd)
expect_true(inherits(m0, "glm"))
expect_false(any(grepl("z", names(coef(m0)))))

# fill mode keeps template values when the grid is coarsened
pf <- pseudo_occ(r, d, mode = "fill", n = 50, template = preds, res = 0.5, max_cells = 100, seed = 1)
expect_equal(nrow(pf), 50)

# clipToCoast passed through occ_range does not clash with its own default
expect_equal(occ_range(d, initialAlpha = 2, clipToCoast = "no")$method, "alpha hull")

# shipped land polygon; default clipToCoast now clips
w <- world_land()
expect_true(inherits(w, "SpatVector"))
hc <- dynamic_alphahull(d, coordHeaders = c("lon", "lat"), initialAlpha = 2)
hn <- dynamic_alphahull(d, coordHeaders = c("lon", "lat"), initialAlpha = 2, clipToCoast = "no")
expect_true(sum(terra::expanse(hc[[1]])) < sum(terra::expanse(hn[[1]])))

# replicate fits with a 2-of-3 vote
mv <- sdm_fit(d, bg, preds, algorithm = "glm", reps = 3, k = 3)
expect_equal(sort(unique(mv$evaluation$rep)), 1:3)
expect_equal(nrow(mv$thresholds), 3)
expect_true(all(terra::values(mv$maps$present$votes) %in% c(0:3, NA)))
expect_equal(terra::values(mv$maps$present$range), terra::values(mv$maps$present$votes >= 2))
expect_error(sdm_fit(d, bg, preds, algorithm = "glm", reps = 3, vote = 4))
