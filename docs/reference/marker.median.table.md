# Marker Median Table

Marker medians per sample

## Usage

``` r
marker.median.table(
  medians,
  population.table,
  samples,
  gate.defs,
  exclude.gating.markers = TRUE,
  min.events = ds.defaults$min.marker.events,
  min.median.events = ds.defaults$min.median.marker.events,
  groups = NULL
)
```

## Arguments

- medians:

  Medians of every sample (as written by
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)).

- population.table:

  Population table of every sample.

- samples:

  Samples to include.

- gate.defs:

  Gate definitions.

- exclude.gating.markers:

  Leave out the channels defining each population.

- min.events:

  Smallest population whose medians are used.

- min.median.events:

  Populations whose median event count across `samples` (zero where
  absent) is below this are dropped.

- groups:

  Group of each sample (named by sample), or `NULL`. When given, a
  population must be measured in at least
  `ds.defaults$min.samples.per.group` samples of every group among
  `samples`, so no group's mean rests on one or two medians.

## Value

List with values (samples x features), meta (feature, population, label,
channel), dropped (every dropped population key), sparse (dropped by the
median event count) and thin.groups (dropped by the per-group rule).
