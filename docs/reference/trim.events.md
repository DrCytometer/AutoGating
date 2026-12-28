# Trim Events

Drop events outside interior quantiles

## Usage

``` r
trim.events(data, q = 0.001)
```

## Arguments

- data:

  Numeric vector or matrix.

- q:

  Quantile; events outside \\(\[Q_q, Q\_{1-q}\]\\) on any column are
  dropped.

## Value

The trimmed vector or matrix.
