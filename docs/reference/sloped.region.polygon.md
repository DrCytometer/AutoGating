# Sloped Region Polygon

Shaped as
[`region.polygon`](https://drcytometer.github.io/AutoGating/reference/region.polygon.md):
one quadrant, a side, an L of three quadrants, or two opposite quadrants
traced through the crossing of the thresholds, with the thresholds
following their functions.

## Usage

``` r
sloped.region.polygon(region, fx, fy, x.lo, x.hi, y.lo, y.hi)
```

## Arguments

- region:

  Character region.

- fx:

  Function: x threshold at each y.

- fy:

  Function: y threshold at each x.

- x.lo, x.hi, y.lo, y.hi:

  Display limits.

## Value

Closed polygon (n x 2 matrix), or an empty matrix.

## Details

Outline of a 2dsep region with sloped thresholds
