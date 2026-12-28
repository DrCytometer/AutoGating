# Trend Composition

The populations of one gate and the rest of their parent are fitted
together, so that their shares add up to 100% at every value of the
variable. Each part is compared with the average of all parts on a log
scale (the centred log-ratio transform of the event counts, half an
event added; Aitchison 1986), the trend's shape is fitted to each, and
the fitted values are turned back into shares.

## Usage

``` r
trend.composition(gating, trend, key)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- trend:

  Result of
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md).

- key:

  Key of a population of the gate.

## Value

List with one element per group (interaction) or one for all samples:
parts, grid, shares (parts x grid), samples, time and observed (samples
x parts). `NULL` when the gate has a single population.

## Details

How the make-up of a gate changes with the variable
