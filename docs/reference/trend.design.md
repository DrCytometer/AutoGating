# Trend Design

Model of a trend test

## Usage

``` r
trend.design(
  time,
  group = rep("all", length(time)),
  variable = "time",
  scale = "linear",
  shape = "curve",
  df = trend.defaults$df,
  boundary = trend.defaults$boundary,
  interaction = FALSE,
  baseline = NULL,
  pairing = NULL,
  covariates = NULL
)
```

## Arguments

- time:

  Value of the variable for each sample.

- group:

  Group of each sample.

- variable:

  Name of the variable.

- scale, shape, df, boundary:

  See
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)
  and
  [`trend.basis`](https://drcytometer.github.io/AutoGating/reference/trend.basis.md).

- interaction:

  Test whether the trend differs between the two groups.

- baseline:

  Reference group (default: the first).

- pairing:

  Individual of each sample, or `NULL`.

- covariates:

  `data.frame` of covariates, or `NULL`.

## Value

List with rows (samples used), t, x, group, group.levels, pairing,
absorbed (the variable is constant within individuals), basis, S (shape
columns), curve and line (each a list with X and columns), group.columns
and notes.
