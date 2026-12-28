# Population Values

Value of a population in each sample

## Usage

``` r
population.values(
  gating,
  key,
  samples,
  measure = "percent",
  use.stats.parent = TRUE
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- key:

  Population key.

- samples:

  Samples.

- measure:

  "percent" (of the parent population, or of the statistics parent) or
  "events".

- use.stats.parent:

  Use the statistics parent when there is one.

## Value

Numeric vector named by sample; `NA` where the value cannot be measured.
