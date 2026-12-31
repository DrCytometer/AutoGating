# Population Conditions

Every condition that defines a population

## Usage

``` r
population.conditions(key, by.name)
```

## Arguments

- key:

  Population key "gate/population".

- by.name:

  Gate definitions by name.

## Value

List from the population's own gate up to the first one. A condition has
`gate`, `population`, `axis`, `channel`, `side` and `stand.in` (the
population is told only by a missing marker, see
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md));
a polygon, and a region on both sides of a threshold, is one condition
with an empty `axis` and `side`.
