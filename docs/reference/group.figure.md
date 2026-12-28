# Group Figure

Values of the most significant results by group

## Usage

``` r
group.figure(values, groups, group.levels, tests, y.title, max.panels = 24L)
```

## Arguments

- values:

  Matrix samples x features.

- groups:

  Named character vector sample -\> group.

- group.levels:

  Group order.

- tests:

  Result table (feature, P.Value, significant).

- y.title:

  Title of the value axis.

- max.panels:

  Most results shown (smallest p-values first).

## Value

A ggplot2 object, or `NULL` when nothing is significant.
