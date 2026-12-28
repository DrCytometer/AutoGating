# Plan Lymphocyte Gate

Gate the T cells on scatter as well

## Usage

``` r
plan.lymphocyte.gate(plan, channel.map)
```

## Arguments

- plan:

  Plan
  ([`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)).

- channel.map:

  Named list channel -\> marker name.

## Value

The plan with the T cells in two steps: a population named by the
markers of T cells, and in it "T cell" with the definition
"scatter:lymphocytes". Unchanged without T cells or without the area
channels of forward and side scatter.
