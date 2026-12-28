# Enrichment Features

Features of the enrichment analysis

## Usage

``` r
enrichment.features(
  gating,
  samples,
  kinds,
  anchor,
  feature.types = enrichment.feature.types,
  use.stats.parent = TRUE,
  min.parent.events = 0L,
  min.marker.events = ds.defaults$min.marker.events,
  exclude.gating.markers = TRUE
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- samples:

  Samples to include.

- kinds:

  Table of
  [`population.kinds`](https://drcytometer.github.io/AutoGating/reference/population.kinds.md).

- anchor:

  Key of the population that abundances are a share of, or "root" for
  all events.

- feature.types:

  Any of "positivity", "subset", "abundance" and "marker".

- use.stats.parent:

  Use statistics parents as denominators.

- min.parent.events:

  Smallest parent measured.

- min.marker.events:

  Smallest population whose medians are used.

- exclude.gating.markers:

  Leave out channels that define each population.

## Value

List with values (samples x features), meta (feature, type, key, parent,
label, marker, channel, depth) and notes.
