# Robust Tail Threshold

Upper tail of the negative population, assumed symmetric about its peak
([`negative.peak`](https://drcytometer.github.io/AutoGating/reference/negative.peak.md))
and normal: \\(peak + z\_{1 - f} s\\) for tail fraction \\(f\\) and
spread \\(s\\)
([`negative.spread`](https://drcytometer.github.io/AutoGating/reference/negative.spread.md)).
[`threshold.tail`](https://drcytometer.github.io/AutoGating/reference/threshold.tail.md)
mirrors the lowest events instead, so a few outliers below the negatives
move it.

## Usage

``` r
threshold.robust.tail(x, tail.fraction = ag.defaults$tail.fraction)
```

## Arguments

- x:

  Numeric vector.

- tail.fraction:

  Fraction of the negative population left above the threshold.

## Value

Numeric threshold.

## Details

Robust tail threshold
