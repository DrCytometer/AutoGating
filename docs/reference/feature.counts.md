# Feature Counts

Events and denominators behind the enrichment's proportions

## Usage

``` r
feature.counts(
  gating,
  samples,
  meta,
  anchor,
  use.stats.parent = TRUE,
  min.parent.events = 0L
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- samples:

  Samples.

- meta:

  Features (feature, type, key).

- anchor:

  Anchor population of the abundances.

- use.stats.parent, min.parent.events:

  See
  [`population.frequency.tables`](https://drcytometer.github.io/AutoGating/reference/population.frequency.tables.md).

## Value

List with counts and denominators (samples x features).
