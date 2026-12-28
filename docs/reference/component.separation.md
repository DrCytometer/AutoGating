# Component Separation

Distance between two components

## Usage

``` r
component.separation(fit)
```

## Arguments

- fit:

  Two-component fit
  ([`fit.mixture`](https://drcytometer.github.io/AutoGating/reference/fit.mixture.md)).

## Value

Distance of the means over the mean standard deviation; 0 where a
component holds less than `ag.resident$min.weight` of the cells.
