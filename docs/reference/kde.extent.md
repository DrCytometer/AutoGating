# Density Extent

Extent of the dense part of a distribution

## Usage

``` r
kde.extent(x, rel.density = ag.defaults$edge.density)
```

## Arguments

- x:

  Numeric vector.

- rel.density:

  Fraction of the peak density.

## Value

`c(lo, hi)`: the lowest and highest points where the density is at least
`rel.density` of its peak.
