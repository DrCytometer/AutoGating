# Anchor Tables

Events of the populations below an anchor population

## Usage

``` r
population.anchor.tables(population.table, samples, anchor = "root")
```

## Arguments

- population.table:

  Population table of every sample (as written by
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)).

- samples:

  Samples to include.

- anchor:

  Key of the anchor population, or "root" for all events.

## Value

List with counts and denominators (samples x populations; `NA` for a
sample without anchor events) and dropped (keys of the populations with
events in too few samples).
