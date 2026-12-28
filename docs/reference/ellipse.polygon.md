# Ellipse Polygon

The `n.sd` standard-deviation ellipse of the events as an
`n.points`-vertex polygon of the same area (models saved with the
retired "ellipse" algorithm).

## Usage

``` r
ellipse.polygon(xy, n.points = 10L, n.sd = 3)
```

## Arguments

- xy:

  Two-column matrix.

- n.points:

  Number of vertices.

- n.sd:

  Size in standard deviations.

## Value

Closed polygon, or `NULL`.

## Details

Ellipse of events as a polygon
