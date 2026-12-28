# Spread Weight

A threshold at the negatives' upper edge moves with that edge. One in
the middle of the gap between two separate populations moves half as far
when the negatives widen. The weight of the spread is thus 1 for the
tail algorithms, and falls to 0.5 for the others as the populations
separate (by the mixture's weight in
[`threshold.blend`](https://drcytometer.github.io/AutoGating/reference/threshold.blend.md)).

## Usage

``` r
spread.weight(x, algorithm)
```

## Arguments

- x:

  Separation channel values.

- algorithm:

  Threshold algorithm.

## Value

Number from 0.5 to 1.

## Details

Part of the negatives' widening that a sloped threshold follows
