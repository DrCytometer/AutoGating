# Frequency Tables

Population counts and denominators per sample

## Usage

``` r
population.frequency.tables(
  population.table,
  samples,
  use.stats.parent = TRUE,
  min.parent.events = ds.defaults$min.parent.events
)
```

## Arguments

- population.table:

  Population table of every sample (as written by
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)).

- samples:

  Samples to include.

- use.stats.parent:

  Use a population's statistics parent as its denominator when it has
  one.

- min.parent.events:

  Smallest denominator measured.

## Value

List with counts and denominators (samples x populations; `NA` where not
measured), dropped and partial (population keys).
