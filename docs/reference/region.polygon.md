# Region Polygon

A rectangle for one quadrant or a whole side, an L for three quadrants,
two rectangles meeting at the threshold crossing for opposite quadrants.

## Usage

``` r
region.polygon(region, tx, ty, x.lo, x.hi, y.lo, y.hi)
```

## Arguments

- region:

  Character region.

- tx, ty:

  Thresholds.

- x.lo, x.hi, y.lo, y.hi:

  Display limits.

## Value

Closed polygon (n x 2 matrix), or an empty matrix.

## Details

Outline of a 2dsep region within display limits
