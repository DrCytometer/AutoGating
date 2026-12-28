# Curve Points

Points along a sloped threshold

## Usage

``` r
curve.points(knots, lo, hi, n = ag.slope$curve.points)
```

## Arguments

- knots:

  Knots.

- lo, hi:

  Range of the other channel.

- n:

  Number of even steps.

## Value

List with `c` (other channel) and `t` (thresholds): `n` even steps plus
the knots between.
