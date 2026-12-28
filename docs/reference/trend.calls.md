# Trend Calls

Which features change with the variable

## Usage

``` r
trend.calls(
  table,
  pval.threshold = 0.05,
  min.r2 = trend.defaults$min.r2,
  call = "either"
)
```

## Arguments

- table:

  Table of
  [`trend.test`](https://drcytometer.github.io/AutoGating/reference/trend.test.md).

- pval.threshold:

  FDR level.

- min.r2:

  Smallest partial R-squared of the test that calls.

- call:

  "either" (curve or slope, each at half the FDR level), "curve" or
  "slope".

## Value

`table` with adj.P.Val, slope.adj.P.Val, called.by, significant,
curve.only (the curve changes but the straight line does not) and
direction ("up" or "down" from the first value to the last).
