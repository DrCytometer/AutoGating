# Dim Population Mixture

Mixture of a dim population and others

## Usage

``` r
fit.dim.mixture(xy, low, n.components, settings = ag.outline)
```

## Arguments

- xy:

  Matrix of the cells positive on the first channel, with the values of
  both channels.

- low:

  Logical, the cells the dim population is looked for in.

- n.components:

  Number of components, the dim one included.

- settings:

  List like `ag.outline`.

## Value

List with `weight`, `mean` and `cov` of the components, the dim one
first, `posterior` (cells x components) and `bic`, or `NULL` where a
component runs empty.
