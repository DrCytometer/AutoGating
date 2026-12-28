# Threshold Crossing

Where an x and a y threshold meet

## Usage

``` r
threshold.crossing(fx, fy, x.lo, x.hi, y.lo, y.hi, n = 1024L)
```

## Arguments

- fx:

  Function: x threshold at each y.

- fy:

  Function: y threshold at each x.

- x.lo, x.hi, y.lo, y.hi:

  Limits.

- n:

  Number of steps along y.

## Value

`c(x, y)`: the meeting point within the limits, or the closest point to
a meeting when they do not meet there.
