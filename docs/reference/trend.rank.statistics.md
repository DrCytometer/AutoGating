# Trend Rank Statistics

Ranking statistics of a trend

## Usage

``` r
trend.rank.statistics(y, design, statistic = "signed.log10p")
```

## Arguments

- y:

  Matrix features x samples.

- design:

  Result of
  [`trend.design`](https://drcytometer.github.io/AutoGating/reference/trend.design.md).

- statistic:

  See
  [`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md).

## Value

As
[`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md)
for the slope, with curve.p (p-value of the curve) and curve.z (its
normal score).
