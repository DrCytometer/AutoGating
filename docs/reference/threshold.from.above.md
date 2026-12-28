# Threshold From Above

Fits the threshold on the first population and pulls it towards the
negatives of each following one (see the header of
`thresholds_from_above.R`).

## Usage

``` r
threshold.from.above(pairs, level, algorithm, params)
```

## Arguments

- pairs:

  List of two-column matrices (separation channel, other channel), one
  per population, anchor first.

- level:

  Index of the population that the gate's own threshold is calculated
  on.

- algorithm:

  Threshold algorithm.

- params:

  Its parameters.

## Value

Knots, or `NULL` when the gate's own threshold is to be used.

## Details

Follow a sloped threshold down the hierarchy
