# Rare Slice Boundary

For rare-population negatives: in one slice of the other channel, the
population whose density peak lies furthest up the separation channel
(peaks below `ag.slope$rare.peak` of the highest are ignored). Its
boundary is the larger of its mirrored lower edge (2 x peak minus the
\\(2q\\) quantile of its events between the deepest density dip on its
left, above any lower peak, and the peak) and its own upper edge (the
\\(1 - 2q\\) quantile of its events between the peak and the first
density dip above it, at most `ag.slope$rare.skew` times the mirrored
edge's distance from the peak), so a stream that trails further up than
down stays negative.

## Usage

``` r
rare.slice.boundary(x, q)
```

## Arguments

- x:

  Separation channel values of the slice.

- q:

  Tail fraction.

## Value

Numeric, or `NULL` when the slice has too few such events.

## Details

Upper boundary of the furthest-up population in one slice
