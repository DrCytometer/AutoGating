# Enrichment Null

Null distribution of a comparison

## Usage

``` r
enrichment.null(y, plan, other, sets, permutations, statistic, progress)
```

## Arguments

- y:

  Matrix features x samples.

- plan:

  Model of the comparison
  ([`enrichment.plans`](https://drcytometer.github.io/AutoGating/reference/enrichment.plans.md)).

- other:

  Group compared with the baseline.

- sets:

  See
  [`enrichment.scores`](https://drcytometer.github.io/AutoGating/reference/enrichment.scores.md).

- permutations:

  Number of permutations.

- statistic:

  See
  [`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md).

- progress:

  Function of the number of permutations done and their total.

## Value

List with es and mean.t (permutations x sets).
