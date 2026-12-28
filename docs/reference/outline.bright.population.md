# Bright Population Outline

Ellipse of a bright population

## Usage

``` r
outline.bright.population(xy, start, settings = ag.bright.outline, bright = 2L)
```

## Arguments

- xy:

  Matrix of the cells positive for the first marker, with the values of
  both markers.

- start:

  Logical, the cells the fit starts from.

- settings:

  List like `ag.bright.outline`.

- bright:

  Column of the second marker.

## Value

Ellipse as a closed polygon (64 x 2 matrix), or `NULL` where the cells
are too few or do not lie apart from the others.
