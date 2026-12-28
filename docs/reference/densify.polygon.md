# Densify Polygon

Inserts evenly spaced points along each edge, so that a polygon keeps
its shape when its vertices are moved to a different (non-linear) axis
transform.

## Usage

``` r
densify.polygon(coords, points.per.edge = 64L, max.spacing = NULL)
```

## Arguments

- coords:

  Polygon vertices (n x 2 matrix).

- points.per.edge:

  Pieces each edge is cut into.

- max.spacing:

  When given, an edge is cut only into as many pieces (up to
  `points.per.edge`) as keep them no longer than this, so a polygon
  whose edges are already short gains no points and repeated conversions
  do not multiply its vertices.

## Value

Matrix of the vertices with the added points.

## Details

Add points along polygon edges
