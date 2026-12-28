# Threshold Boundaries

Boundary entries of a threshold gate

## Usage

``` r
threshold.boundaries(
  gate.def,
  tx,
  ty,
  x.values = NULL,
  y.values = NULL,
  ctx = gate.context(),
  curves = list()
)
```

## Arguments

- gate.def:

  Gate definition.

- tx, ty:

  Thresholds (`ty` `NA` for 1dsep).

- x.values, y.values:

  Events on each axis (for the drawing limits); a sloped 1dsep threshold
  is drawn against its view channel (`y.values`).

- ctx:

  Calculation context.

- curves:

  Named list axis -\> knots of the axes whose thresholds are sloped;
  their entries keep the knots as `curve.x` / `curve.y` and their
  outlines follow them.

## Value

Named list of boundary entries; outlines are drawn to the display
limits, thresholds are open-ended.
