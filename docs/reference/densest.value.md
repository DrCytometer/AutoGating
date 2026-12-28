# Densest Value

Value at which events are densest

## Usage

``` r
densest.value(x)
```

## Arguments

- x:

  Numeric vector.

## Value

Position of the highest point of the density of `x` (bandwidth by
Sheather and Jones) within the range of `x`, on at most
`ag.slope$density.events` evenly spaced order statistics.
