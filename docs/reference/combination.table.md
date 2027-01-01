# Combination Table

Cells in each combination of the chosen populations

## Usage

``` r
combination.table(model, result, sample)
```

## Arguments

- model:

  Gating model with `metadata$combinations`
  ([`add.combinations`](https://drcytometer.github.io/AutoGating/reference/add.combinations.md)).

- result:

  Gating result of one sample
  ([`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md)).

- sample:

  Sample name.

## Value

`data.frame` with the columns of
[`population.table`](https://drcytometer.github.io/AutoGating/reference/population.table.md),
after `sample` and before `n.positive`, the number of the populations a
combination is inside of; `gate` is the name of the combinations and
`population` the combination. `NULL` when none are chosen. Combinations
of populations that the model no longer has, or whose gates were not
applied, are left out.
