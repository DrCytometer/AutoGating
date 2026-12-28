# Group Values Figure

Dot and violin plot of one value by group

## Usage

``` r
group.values.figure(
  values,
  groups,
  group.levels = unique(groups),
  title = NULL,
  subtitle = NULL,
  y.title = "% of parent",
  colours = group.colours(group.levels)
)
```

## Arguments

- values:

  Numeric vector named by sample.

- groups:

  Group of each sample (named by sample).

- group.levels:

  Groups shown, in order.

- title, subtitle, y.title:

  Texts.

- colours:

  Named colours of the groups.

## Value

A ggplot2 object whose data have columns sample, group, value, position
and x (where the dot is drawn), or `NULL` without values.
