# Species' evolutionary distinctiveness

Calculates evolutionary distinctiveness measures for a suite of species
by: a) equal splits (Redding and Mooers 2006) b) fair proportions (Isaac
et al., 2007). This a new implementation of the picante function
`evol.distinct` however allowing multifurcations and can be orders of
magnitude faster.

## Usage

``` r
evol_distinct(
  tree,
  type = c("equal.splits", "fair.proportion"),
  scale = FALSE,
  use.branch.lengths = TRUE,
  ...
)
```

## Arguments

- tree:

  an object of class `phylo`.

- type:

  a\) equal splits (Redding and Mooers 2006) or b) fair proportions
  (Isaac et al., 2007)

- scale:

  The scale option refers to whether or not the phylogeny should be
  scaled to a depth of 1 or, in the case of an ultrametric tree, scaled
  such that branch lengths are relative.

- use.branch.lengths:

  If use.branch.lengths=FALSE, then all branch lengths are changed to 1.

- ...:

  Further arguments passed to or from other methods.

## Value

a named vector with species scores.

## References

Redding, D.W. and Mooers, A.O. (2006). Incorporating evolutionary
measures into conservation prioritisation. *Conservation Biology*,
**20**, 1670–1678.

Isaac, N.J.B., Turvey, S.T., Collen, B., Waterman, C. and Baillie,
J.E.M. (2007). Mammals on the EDGE: conservation priorities based on
threat and phylogeny. *PLoS ONE*, **2**, e296.

## See also

[`evol.distinct`](https://rdrr.io/pkg/picante/man/evol.distinct.html),
[`phyloregion`](https://phyloregion.com/reference/phyloregion.md)

## Author

Klaus Schliep

## Examples

``` r
tree <- ape::rcoal(10)
evol_distinct(tree)
#>        t3        t2        t1        t8        t5        t6        t9       t10 
#> 0.6133983 0.3302277 0.3302277 0.8343414 0.5898186 0.4226639 0.3184401 0.2317007 
#>        t4        t7 
#> 0.1466598 0.1466598 
evol_distinct(tree, type = "fair.proportion")
#>        t3        t2        t1        t8        t5        t6        t9       t10 
#> 0.4980608 0.3878964 0.3878964 0.7450062 0.4416925 0.3698633 0.3388937 0.2927237 
#>        t4        t7 
#> 0.2510524 0.2510524 
```
