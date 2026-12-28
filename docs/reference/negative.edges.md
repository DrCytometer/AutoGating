# Negative Edges

Upper edge of the negatives on each side of the other marker

## Usage

``` r
negative.edges(pair, knots, split, z)
```

## Arguments

- pair:

  Two-column matrix: separation channel, other channel.

- knots:

  Knots of the present threshold; the cells below it are the negatives.

- split:

  Threshold on the other channel.

- z:

  Distance of the edge from the negatives' peak, in spreads.

## Value

Matrix with one row for the cells below and one for those above `split`,
and columns `at` (median of the other channel), `edge` and `n`; `at` and
`edge` are `NA` with too few negatives.
