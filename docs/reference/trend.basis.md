# Trend Basis

Natural cubic spline basis (Hastie, Tibshirani and Friedman, The
Elements of Statistical Learning, equations 5.4 and 5.5), centred and
orthonormalised on the fitting values; a straight line; or an indicator
per distinct value.

## Usage

``` r
trend.basis(
  x,
  shape,
  df = trend.defaults$df,
  boundary = trend.defaults$boundary
)
```

## Arguments

- x:

  Fitting values.

- shape:

  "curve", "line" or "points".

- df:

  Degrees of freedom of the curve.

- boundary:

  Quantile of the outer knots.

## Value

List with at (function giving the columns at any values), df and knots.

## Details

Columns of the shape of a trend
