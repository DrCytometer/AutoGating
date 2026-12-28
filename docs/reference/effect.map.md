# Effect Map

Effect map of statistics results

## Usage

``` r
effect.map(tests, fill.title, max.rows = 60L)
```

## Arguments

- tests:

  Result table (feature, comparison, logFC, P.Value, significant).

- fill.title:

  Title of the colour scale.

- max.rows:

  Most results shown (smallest p-values first).

## Value

A ggplot2 object with attribute features (from the lowest row up), or
`NULL` when nothing is significant.
