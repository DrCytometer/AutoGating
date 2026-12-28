# Density Outline

Outline of the densest part of a set of events

## Usage

``` r
outline.densest.part(xy, limits, keep = ag.landmark$keep)
```

## Arguments

- xy:

  Two-column matrix.

- limits:

  Range of the grid, `c(x.lo, x.hi, y.lo, y.hi)`.

- keep:

  Share of the events inside the outline.

## Value

Two-column matrix of outline points; pieces smaller than 5\\ largest are
left out.
