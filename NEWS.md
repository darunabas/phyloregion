# Changes in `phyloregion` version 2.1.0.9000 (development)

* Bug fixes from GitHub issues: phylo_endemism() accepts a data.frame or matrix and returns values for
  community matrices without row names (#22); mean_dist() reads CSV or .rds files, accepts matrices and
  matrices with different sites (#14); dense2sparse() uses a non-numeric first column as site names (#9);
  clearer errors in phylobeta() for mismatched labels (#9) and in phyloregion() for a non-dist x or a pol
  without a grids column (#16, #18).

* New species distribution modelling workflow, from occurrence points to range maps, in base R and terra:
  occ_clean() and occ_thin() (cleaning; grid thinning that never duplicates records), dynamic_alphahull()
  (same arguments as rangeBuilder::getDynamicAlphaHull, with true curved alpha-shape edges) and occ_range()
  (alpha hull with a Voronoi fallback and native-region clipping), disp_rate() (phylogenetic Brownian-motion
  dispersal rate, matching castor::fit_sbm_const) and rate_lookup(), calib_area() (dispersal-constrained
  calibration area), pseudo_occ() (range-based pseudo-occurrences), occ_background() (bias-weighted background
  points), sdm_fit() (logistic GLM + MaxEnt ensemble with spatial block cross-validation on real records, TSS at
  the chosen threshold, Boyce index, one threshold for all projections) and sdm_batch() (many species, resumable).

* dynamic_alphahull() follows rangeBuilder::getDynamicAlphaHull: the alpha-convex hull of alphahull::ahull, the same
  stopping rule (first test on the raw hull, later ones on the buffered hull; each ring a piece) and convex-hull
  fallback. Same alpha on 43 of 43 test sets, about 10 times faster. The polygon is the true alpha hull: rangeBuilder
  closes some edges with straight lines where its chain of arcs breaks, so shapes can differ. occ_range() uses the
  Voronoi range when the hull falls back to a convex hull.

* New world_land(): Natural Earth 1:50m land polygons shipped with the package. dynamic_alphahull() uses it by default
  to clip to the coast, as rangeBuilder does, instead of skipping the clipping.

* sdm_fit(): new reps and vote arguments. With reps = 3 the model is fitted three times with different folds and a
  cell is in the range if at least 2 fits predict it, as in the GreenMaps production runs. The default threshold is
  now "maxTSS", as in sdm(); the cut-offs of all three rules are returned in thresholds, and a number can be given.

* sdm() is superseded by sdm_fit(); it still runs and prints a one-time note pointing to the new workflow.

* Fixed pseudo_occ(mode = "fill") returning no points when a template grid had to be coarsened, and occ_range()
  silently falling back to a Voronoi range when clipToCoast was passed to it.

* sdm_fit(): the GLM no longer fails when a predictor is constant in the training data (e.g. no rangeland within a
  species' calibration area); such predictors are dropped and near-constant ones enter as linear terms.

* New vignette "From occurrence points to range maps: the SDM workflow".

* optimal_phyloregion() is much faster and works on large dissimilarity matrices: the explained variance for each k
  is now read straight from the dist object (only the rows of the smaller half of each split), instead of building
  the full matrix for every cluster and every k. Same results; about 40 times faster at 4,000 sites, and 20,000
  sites now take seconds.

* PD_ses() is rebuilt on the presence-absence null models of vegan::commsim ("r00", "r0", "r1", "r2", "c0",
  "quasiswap", "curveball", "swap", ...) with sparse matrices. For r00, r0, r1, r2 and c0 the null of each site is
  computed exactly without simulating whole matrices (per richness value, or one null shared by all sites); the
  other models are simulated with vegan in batches, the PD of each batch in one sparse product. On the africa data
  (999 reps) the exact routes take 0-27 s against 16-43 s for vegan simulation, with the same effect sizes
  (r >= 0.998); c0 and r00 take well under a second. Sequential models now default to burnin = 1000 and thin = 100:
  without thinning the null SD was too small and effect sizes too large. "tipshuffle", "rowwise" and "colwise"
  still work and map to r0, c0 and r0. "rowwise" now keeps species frequencies and "colwise" is no longer degenerate.
  New vignette "Standardized effect size of phylogenetic diversity with PD_ses".

* phylobeta_ses() is rebuilt with sparse matrices. Pairwise phylogenetic dissimilarity of each null community is
  computed in one sparse cross-product, and only running sums are kept, so memory no longer grows with reps (the old
  version stored every null value: 16 GB for 2,000 sites and 1,000 reps). About twice as fast on large data. Any
  presence-absence model of vegan::commsim can now be used besides "tipshuffle" (the default; "colwise" is the same);
  "rowwise" now keeps species frequencies ("c0") instead of relabelling pairs. Sequential models default to
  burnin = 1000 and thin = 100. New phylobeta_pvalue in the output; z is NA where the null SD is zero (it was set
  as if the SD were 1). New vignette "Standardized effect size of phylogenetic beta diversity with phylobeta_ses".

* New tpd_space() and its plot method: the global trait space (functional spectrum) of a set of species, as in
  Carmona et al. (2021, Fig. 1): mixed-trait PCA, species density as quantiles with 0.5 and 0.99 contours, trait
  loadings as arrows and the space occupied. A subset (e.g. threatened species) can be drawn in the same space.

* New tpd_response() and its plot method: a GAM of any species property (e.g. threatened or not) over the trait
  space, mapped inside the space occupied by species with known values (Carmona et al. 2021, Fig. 2).

* The TPD vignette has a new 3-D figure explaining the trait space as a sand playground, and a section on the
  global trait space.

# [November 13, 2026] Changes in `phyloregion` version 2.1.0.

* Revised and improved the function sdm to return the evaluation threshold.

* Fixed sdm() failing with algorithm = "all" (the default) and algorithm = "GLM".

* sdm() now returns the continuous habitat suitability for every algorithm in raw_habitatsuit.

* Replaced the deprecated structure(.Names = ) call in phylobeta_core (CRAN check NOTE).

* New functions tpd_alpha(), tpd_beta_core() and tpd_beta() compute functional alpha diversity (richness, evenness, redundancy, community weighted means) and functional beta diversity split into unique (turnover-like) and nested components, using trait probability densities for any mix of continuous and categorical traits (Carmona et al. 2016).

* New functions tpd_groups() and tpd_extinction() describe the trait spectra of groups of species (for example threatened versus non-threatened) and simulate the erosion of functional diversity under extinction scenarios, with random loss of the same number of species as a null model (Carmona et al. 2021).

* New vignette: Functional diversity with trait probability densities.

# [July 14, 2025] Changes in `phyloregion` version 1.0.9.

* Prepared and updated package for CRAN.

* Revised and updated plot_pie to plot_spatial_membership and now uses blended color visualization.

* Automatically adjusts radius depending on the projection system (e.g., EPSG:4326 vs EPSG:6933).

* Added new functions backg, randpoints, rast_quantile, rast_hotspot

* Updated documentation and examples accordingly.


# [April 25, 2023] Changes in `phyloregion` version 1.0.8.

* Prepared and updated package for CRAN.

* Revised all spatial functions to use functions in `terra` throughout.

* Discontinued use of `raster`, `rgeos` and `sp` packages.

* pd and beta diversity functions now accepts a community matrix of class matrix
  
  or an `phyloseq` object as input.


# [April 30, 2021] Changes in `phyloregion` version 1.0.5

* Revised `plot_swatch` to use `col` instead of palette argument.

* Added new function, `sdm`, for species distribution modelling.

* Improved functions for transforming converting input data.


# [July 19, 2020] Changes in `phyloregion` version 1.0.3

* Removed `plot_evoldistinct` because the functionality is replaced 
with `plot_swatch`.

* `plot.phyloregion` and the generic `plot` function are now exported and both 
produce the same result. 

* Changed title to "`phyloregion`: R package for biogeographic 
regionalization and macroecology"

* Improvements in the vignettes with several examples.


# [March 30, 2020] `phyloregion` version 1.0.0

* This is the first CRAN release of phyloregion.
