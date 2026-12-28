# Simplify Polygon

Drops the vertices of a closed polygon that lie within `tolerance` of
the straight line through the vertices kept on either side of them
(Douglas-Peucker). The outline moves by at most `tolerance`; the first
and last vertex are kept, so a closed polygon stays closed.

## Usage

``` r
simplify.polygon(coords, tolerance)
```

## Arguments

- coords:

  Polygon vertices (n x 2 matrix).

- tolerance:

  Largest distance of a dropped vertex from the outline.

## Value

Matrix of the kept vertices.

## Details

Drop polygon vertices that do not change its outline
