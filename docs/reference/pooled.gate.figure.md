# Pooled Gate Figure

Biplot of a population in one group of samples

## Usage

``` r
pooled.gate.figure(
  gating,
  key,
  samples,
  title,
  dir = NULL,
  max.events = 100000L,
  use.stats.parent = TRUE,
  pooled = pooled.population(gating, key, samples, dir, max.events)
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
  with display events.

- key:

  Population key.

- samples:

  Samples pooled.

- title:

  Title (e.g. the group).

- dir, max.events:

  See
  [`pooled.population`](https://drcytometer.github.io/AutoGating/reference/pooled.population.md).

- use.stats.parent:

  Mean share given within the statistics parent.

- pooled:

  Result of
  [`pooled.population`](https://drcytometer.github.io/AutoGating/reference/pooled.population.md).

## Value

An `ag.gate.figure` object, or `NULL` without events.
