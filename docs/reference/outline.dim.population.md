# Dim Population Outline

Outline of a dim population

## Usage

``` r
outline.dim.population(xy, low, settings = ag.outline)
```

## Arguments

- xy:

  Matrix of the cells positive on the first channel, with the values of
  both channels.

- low:

  Logical, the cells the dim population is looked for in.

- settings:

  List like `ag.outline`.

## Value

Ellipse as a closed polygon (64 x 2 matrix), or `NULL` where the cells
are too few or no population of their own (`ag.outline`).
