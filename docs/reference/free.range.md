# Free Range of a Threshold

How far a threshold can move before it enters other cells

## Usage

``` r
free.range(v, wanted, settings = ag.backgate)
```

## Arguments

- v:

  Distance from the threshold, in the direction of the move, of the
  parent's events that belong to no population asking for the move.

- wanted:

  Move asked for.

- settings:

  Settings, as `ag.backgate`.

## Value

The move, at most `wanted`.
