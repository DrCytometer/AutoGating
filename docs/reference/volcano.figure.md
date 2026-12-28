# Volcano Figure

Volcano plot of statistics results

## Usage

``` r
volcano.figure(tests, x.title, n.labels = 8L)
```

## Arguments

- tests:

  Result table (feature, comparison, logFC, P.Value, significant,
  threshold).

- x.title:

  Title of the difference axis.

- n.labels:

  Significant results labelled per comparison (smallest p-values first).

## Value

A ggplot2 object, or `NULL` without results.
