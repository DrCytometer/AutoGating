# Trend Plot

One feature against the variable

## Usage

``` r
trend.plot(
  trend,
  key,
  kind = "frequencies",
  percent = FALSE,
  line = FALSE,
  title = NULL
)
```

## Arguments

- trend:

  Result of
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md).

- key:

  Feature.

- kind:

  "frequencies", "counts" or "markers".

- percent:

  For frequencies: percentages of the parent, with the curve fitted to
  the log2 odds turned back into percentages.

- line:

  Add the straight line with the fitted slope.

- title:

  Title (default the label of the feature).

## Value

A ggplot2 object whose data have columns sample, x and value, or `NULL`
when the feature was not tested. With an interaction and paired samples
the difference between the groups is the lower panel.
