# Tail Threshold

Upper tail of the negative population, assumed symmetric about its peak
([`negative.peak`](https://drcytometer.github.io/AutoGating/reference/negative.peak.md)):
\\(2 \cdot peak - Q\_{2 f}(\mathrm{events\\ below\\ the\\ peak})\\) for
tail fraction \\(f\\).

## Usage

``` r
threshold.tail(x, tail.fraction = ag.defaults$tail.fraction)
```

## Arguments

- x:

  Numeric vector.

- tail.fraction:

  Fraction of the negative population left above the threshold.

## Value

Numeric threshold.

## Details

Tail threshold
