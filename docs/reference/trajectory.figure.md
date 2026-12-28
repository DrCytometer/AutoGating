# Trajectory Figure

Fitted curves of the called features

## Usage

``` r
trajectory.figure(test, max.rows = 80L)
```

## Arguments

- test:

  Result of
  [`trend.test`](https://drcytometer.github.io/AutoGating/reference/trend.test.md)
  with patterns.

- max.rows:

  Most features shown (smallest FDR first).

## Value

A ggplot2 object with attribute features (from the lowest row up), or
`NULL` when nothing is called.
