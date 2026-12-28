# Pooled Populations

The display events of each population's parent population, pooled over
the samples with an equal share of each (a seeded subsample). The events
of a sample are read once for all populations.

## Usage

``` r
pooled.populations(
  gating,
  keys,
  samples,
  dir = NULL,
  max.events = 100000L,
  seed = 0L,
  progress = NULL
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- keys:

  Population keys (`"gate/population"`).

- samples:

  Samples to pool.

- dir:

  Statistics directory of the run (default: where the run wrote it).

- max.events:

  Most events in all of one population.

- seed:

  Seed of the subsamples.

- progress:

  Function of a fraction, or `NULL`.

## Value

List named by key of lists with events (matrix with the channels of the
gate), fractions (share of the pooled events in each population of the
gate) and samples (those with events); `NULL` for a population without
events.

## Details

Events of the parents of populations, pooled over samples
