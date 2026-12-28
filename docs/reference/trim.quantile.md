# Trim Quantile

Share of events trimmed from each end of a channel

## Usage

``` r
trim.quantile(gate.param)
```

## Arguments

- gate.param:

  Gate parameters.

## Value

`quantile.trim`, by default 0 for a split boundary
([`fit.split.threshold`](https://drcytometer.github.io/AutoGating/reference/fit.split.threshold.md))
and `ag.defaults$quantile.trim` otherwise.
