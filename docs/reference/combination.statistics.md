# Combination Statistics

Tests the share of the parent population in each combination of markers
([`add.combinations`](https://drcytometer.github.io/AutoGating/reference/add.combinations.md))
between groups of samples, with the test
[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
uses for the population frequencies. The shares of one parent add up to
100%, so a combination also falls when another rises: read the results
of one set together.

## Usage

``` r
combination.statistics(gating, sample.table, ..., output.dir = NULL)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
  with combinations.

- sample.table, ...:

  See
  [`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md).

- output.dir:

  Optional folder for the tables and figures. Use another one than for
  the populations: the files have the same names.

## Value

The result of
[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md),
whose `frequencies` are those of the combinations.

## Details

Compare marker combinations between groups of samples

## See also

[`combination.figure`](https://drcytometer.github.io/AutoGating/reference/combination.figure.md)
