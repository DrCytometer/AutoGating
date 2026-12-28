# Threshold Steps

Steps along a threshold function

## Usage

``` r
threshold.steps(f, a, b, n = ag.slope$curve.points)
```

## Arguments

- f:

  Threshold function
  ([`threshold.function`](https://drcytometer.github.io/AutoGating/reference/threshold.function.md)).

- a, b:

  Ends on the other channel, in drawing order.

- n:

  Number of even steps.

## Value

Values of the other channel from `a` to `b`: even steps plus the
function's breaks between them.
