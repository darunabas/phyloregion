# Package index

## Community data

Build and convert site-by-species matrices from points, polygons and
rasters.

- [`fishnet()`](https://phyloregion.com/reference/fishnet.md) : Create
  fishnet of regular grids
- [`rast2comm()`](https://phyloregion.com/reference/rast2comm.md)
  [`polys2comm()`](https://phyloregion.com/reference/rast2comm.md)
  [`points2comm()`](https://phyloregion.com/reference/rast2comm.md) :
  Convert raw input distribution data to community
- [`read.community()`](https://phyloregion.com/reference/read.community.md)
  : Read in sparse community matrices
- [`long2sparse()`](https://phyloregion.com/reference/long2sparse.md)
  [`sparse2long()`](https://phyloregion.com/reference/long2sparse.md)
  [`dense2sparse()`](https://phyloregion.com/reference/long2sparse.md)
  [`sparse2dense()`](https://phyloregion.com/reference/long2sparse.md)
  [`long2dense()`](https://phyloregion.com/reference/long2sparse.md)
  [`dense2long()`](https://phyloregion.com/reference/long2sparse.md) :
  Conversion of community data
- [`match_phylo_comm()`](https://phyloregion.com/reference/match_phylo_comm.md)
  : Match taxa and in phylogeny and community matrix
- [`selectbylocation()`](https://phyloregion.com/reference/selectbylocation.md)
  : Select polygon features from another layer and adds polygon
  attributes to layer
- [`random_species()`](https://phyloregion.com/reference/random_species.md)
  : Generate random species distributions in space
- [`plot(`*`<sparse>`*`)`](https://phyloregion.com/reference/plot.sparse.md)
  : Create illustrative sparse matrix

## Phylogenetic diversity and endemism

Fast alpha-diversity measures on large trees.

- [`PD()`](https://phyloregion.com/reference/PD.md)
  [`RPD()`](https://phyloregion.com/reference/PD.md) : Phylogenetic
  diversity
- [`PD_ses()`](https://phyloregion.com/reference/PD_ses.md) :
  Phylogenetic diversity standardized for species richness
- [`phylo_endemism()`](https://phyloregion.com/reference/phylo_endemism.md)
  : Phylogenetic Endemism
- [`weighted_endemism()`](https://phyloregion.com/reference/weighted_endemism.md)
  : Measure the distribution of narrow-ranged or endemic species.
- [`evol_distinct()`](https://phyloregion.com/reference/evol_distinct.md)
  : Species' evolutionary distinctiveness
- [`EDGE()`](https://phyloregion.com/reference/EDGE.md) : Evolutionary
  Distinctiveness and Global Endangerment

## Beta diversity and regionalization

Compositional turnover and biogeographic regions.

- [`beta_core()`](https://phyloregion.com/reference/beta_diss.md)
  [`beta_diss()`](https://phyloregion.com/reference/beta_diss.md) :
  Taxonomic (non-phylogenetic) beta diversity
- [`phylobeta_core()`](https://phyloregion.com/reference/phylobeta.md)
  [`phylobeta()`](https://phyloregion.com/reference/phylobeta.md) :
  Phylogenetic beta diversity
- [`phylobeta_ses()`](https://phyloregion.com/reference/phylobeta_ses.md)
  : Phylogenetic beta diversity standardized for species beta diversity
- [`unifrac()`](https://phyloregion.com/reference/unifrac.md) : UniFrac
  distance
- [`mean_dist()`](https://phyloregion.com/reference/mean_dist.md) : Mean
  distance matrix from a set of distance matrices
- [`phyloregion()`](https://phyloregion.com/reference/phyloregion.md)
  [`infomap()`](https://phyloregion.com/reference/phyloregion.md) :
  Compute phylogenetic regionalization and evolutionary distinctiveness
  of phyloregions
- [`optimal_phyloregion()`](https://phyloregion.com/reference/optimal_phyloregion.md)
  : Determine optimal number of clusters
- [`select_linkage()`](https://phyloregion.com/reference/select_linkage.md)
  : Cluster algorithm selection and validation
- [`fitgom()`](https://phyloregion.com/reference/fitgom.md) : Fits Grade
  of membership models for biogeographic regionalization
- [`indicators()`](https://phyloregion.com/reference/indicators.md) :
  Top driving species in phyloregions
- [`counts()`](https://phyloregion.com/reference/counts.md) :
  Phyloregions for functional traits and phylogeny

## Functional diversity

Functional beta diversity for mixed continuous and categorical traits.

- [`functional_beta()`](https://phyloregion.com/reference/functional_beta.md)
  : Functional beta diversity for mixed-type functional traits

## Species distribution modelling

From occurrence records to range maps.

- [`backg()`](https://phyloregion.com/reference/backg.md)
  [`randpoints()`](https://phyloregion.com/reference/backg.md) : Sample
  background points
- [`sdm()`](https://phyloregion.com/reference/sdm.md) : Fast species
  distribution model

## Phylogenies

- [`timeslice()`](https://phyloregion.com/reference/timeslice.md) :
  Slice phylogenetic tree at various time depths
- [`get_clades()`](https://phyloregion.com/reference/get_clades.md) :
  Get descendant nodes of phylogeny at a given time depth
- [`collapse_range()`](https://phyloregion.com/reference/collapse_range.md)
  : Collapse nodes and ranges based on divergence times
- [`phylobuilder()`](https://phyloregion.com/reference/phylobuilder.md)
  : Create a subtree with largest overlap from a species list.
- [`tree_sampler()`](https://phyloregion.com/reference/tree_sampler.md)
  : Subset trees from posterior distribution of trees.

## Mapping and visualization

- [`coldspots()`](https://phyloregion.com/reference/coldspots.md)
  [`hotspots()`](https://phyloregion.com/reference/coldspots.md)
  [`rast_hotspot()`](https://phyloregion.com/reference/coldspots.md) :
  Computes biodiversity coldspots and hotspots
- [`rast_quantile()`](https://phyloregion.com/reference/rast_quantile.md)
  : Standardizes raster values for mapping
- [`choropleth()`](https://phyloregion.com/reference/choropleth.md) :
  Bin values
- [`plot(`*`<phyloregion>`*`)`](https://phyloregion.com/reference/plot.phyloregion.md)
  [`plot_NMDS()`](https://phyloregion.com/reference/plot.phyloregion.md)
  [`text_NMDS()`](https://phyloregion.com/reference/plot.phyloregion.md)
  : Visualize biogeographic patterns
- [`map_trait()`](https://phyloregion.com/reference/map_trait.md) : Map
  species' trait values in geographic space
- [`nodepie()`](https://phyloregion.com/reference/nodepie.md) : Label
  phylogenetic nodes using pie
- [`arc_labels()`](https://phyloregion.com/reference/arc_labels.md) :
  Add arc labels to plotted phylogeny
- [`hexcols()`](https://phyloregion.com/reference/hexcols.md) : Generate
  diverging colors in HCL colour space.

## Data and utilities

- [`plot_pie()`](https://phyloregion.com/reference/plot_pie.md) :
  Visualize biogeographic patterns using pie charts
- [`africa`](https://phyloregion.com/reference/africa.md) : Plants of
  southern Africa
- [`dirpath()`](https://phyloregion.com/reference/dirpath.md) : Get
  current directory
- [`phyloregion-package`](https://phyloregion.com/reference/phyloregion-package.md)
  : Biogeographic regionalization and macroecology
- [`reexports`](https://phyloregion.com/reference/reexports.md)
  [`Matrix`](https://phyloregion.com/reference/reexports.md)
  [`sparseMatrix`](https://phyloregion.com/reference/reexports.md) :
  Objects exported from other packages
