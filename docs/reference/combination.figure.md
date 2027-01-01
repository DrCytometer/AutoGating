# Combination Figure

The share of the parent population in each combination of markers, one
dot per sample and a bar at the median of each group. Combinations are
sorted by how many of the markers they are positive for; the one
negative for all is left out, because its share is what remains. The
axis has a square-root scale, on which rare combinations stay visible.

## Usage

``` r
combination.figure(
  gating,
  groups,
  group.levels = unique(groups),
  name = NULL,
  stats = NULL
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
  with combinations.

- groups:

  Group of each sample (named by sample).

- group.levels:

  Groups shown, in order.

- name:

  Name of the combinations
  ([`add.combinations`](https://drcytometer.github.io/AutoGating/reference/add.combinations.md)),
  by default the first in the run.

- stats:

  Result of
  [`combination.statistics`](https://drcytometer.github.io/AutoGating/reference/combination.statistics.md):
  a star marks the significant combinations.

## Value

A ggplot2 object.

## Details

Draw marker combinations by group
