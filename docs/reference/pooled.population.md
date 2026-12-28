# Pooled Population

Events of a population's parent, pooled over samples

## Usage

``` r
pooled.population(
  gating,
  key,
  samples,
  dir = NULL,
  max.events = 100000L,
  seed = 0L
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- key:

  Population key.

- samples:

  Samples to pool.

- dir:

  Statistics directory of the run (default: where the run wrote it).

- max.events:

  Most events in all of one population.

- seed:

  Seed of the subsamples.

## Value

The entry of
[`pooled.populations`](https://drcytometer.github.io/AutoGating/reference/pooled.populations.md)
for `key`.
