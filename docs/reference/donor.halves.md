# Donor Halves

Splits of donors into two halves

## Usage

``` r
donor.halves(donors, n.splits = 10L, seed = 0L)
```

## Arguments

- donors:

  Donor names.

- n.splits:

  Largest number of splits.

- seed:

  Seed of the draw when there are more possible splits.

## Value

List of logical vectors over `donors`, `TRUE` for the first half; no two
describe the same split.
