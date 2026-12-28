# Enrichment Plans

Models of the comparisons

## Usage

``` r
enrichment.plans(design, min.samples, min.group.samples, min.relabellings)
```

## Arguments

- design:

  Samples, groups and contrasts
  ([`comparison.design`](https://drcytometer.github.io/AutoGating/reference/comparison.design.md)).

- min.samples, min.group.samples:

  Fewest samples of a comparison and of each of its groups.

- min.relabellings:

  Fewest distinct labellings of a comparison whose labels move
  individual by individual.

## Value

List with plans and blocked (why comparisons are not tested, named by
comparison). A plan has samples, x (design matrix), columns (group to
column), codes, groups, others (groups compared with the first),
pairing, block and groups.only.
