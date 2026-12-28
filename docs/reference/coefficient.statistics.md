# Coefficient Statistics

Statistics of one coefficient of a linear model

## Usage

``` r
coefficient.statistics(
  y,
  x,
  column,
  statistic = "signed.log10p",
  covariance = NULL
)
```

## Arguments

- y, x, covariance:

  See
  [`model.fit`](https://drcytometer.github.io/AutoGating/reference/model.fit.md).

- column:

  Column of `x`.

- statistic:

  See
  [`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md).

## Value

As
[`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md),
with one column.
