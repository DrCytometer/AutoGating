# Positive Tail Threshold

[`threshold.robust.tail`](https://drcytometer.github.io/AutoGating/reference/threshold.robust.tail.md)
turned round, for a marker that nearly all events carry: the tallest
density peak in the upper half of the range is taken as the positive
population, and the threshold leaves the fraction `tail.fraction` of it
below.

## Usage

``` r
threshold.positive.tail(x, tail.fraction = ag.defaults$tail.fraction)
```

## Arguments

- x:

  Numeric vector.

- tail.fraction:

  Fraction of the positive population left below the threshold.

## Value

Numeric threshold.

## Details

Lower edge of the positive population
