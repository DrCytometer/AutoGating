# Threshold Function

Threshold as a function of the other channel

## Usage

``` r
threshold.function(knots, constant)
```

## Arguments

- knots:

  Knots, or `NULL` for a straight threshold.

- constant:

  Threshold of a straight threshold.

## Value

Function of the other channel's values; its `breaks` attribute holds the
knots' positions on the other channel, where an outline must have a
vertex.
