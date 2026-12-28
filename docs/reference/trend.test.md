# Trend Test

Trend of every feature with a numeric variable

## Usage

``` r
trend.test(
  values,
  time,
  variable = "time",
  unit = "",
  ...,
  pval.threshold = 0.05,
  min.r2 = trend.defaults$min.r2,
  call = "either",
  meta = NULL,
  grid.points = 50L
)
```

## Arguments

- values:

  Matrix samples x features on the scale tested.

- time:

  Value of the variable for each sample.

- variable, unit:

  Names for notes and figures.

- ...:

  Design arguments
  ([`trend.design`](https://drcytometer.github.io/AutoGating/reference/trend.design.md)).

- pval.threshold, min.r2, call:

  See
  [`trend.calls`](https://drcytometer.github.io/AutoGating/reference/trend.calls.md).

- meta:

  Optional `data.frame` merged onto the table by feature.

- grid.points:

  Points the curves are given on.

## Value

List with table (one row per feature), grid (values of the variable),
curves and curve.se (features x grid; the difference between the groups
with an interaction), group.curves and group.curve.se (per group, for an
interaction without pairing), notes and settings.
