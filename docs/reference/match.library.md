# Match Library

Library rows matched to features

## Usage

``` r
match.library(library, features, cell.types, marker.readout = "positivity")
```

## Arguments

- library:

  Library
  ([`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)).

- features:

  Feature table (feature, type, key, parent, marker, depth, kept,
  orientation).

- cell.types:

  Table of
  [`map.cell.types`](https://drcytometer.github.io/AutoGating/reference/map.cell.types.md).

- marker.readout:

  "positivity" (the fraction positive when there is a gate for it, else
  the median) or "median" (the other way round).

## Value

The library's immune_state, cell_type, feature_kind, marker, direction,
weight and citation with population, feature, sign (1 or -1: how the
feature moves when the state is gained; 0 without a match), status
("matched", "no population" or "no feature") and detail.
