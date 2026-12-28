# Diagonal Axis Dropped

A shape drawn below a diagonal stream (Spike+ cells under a stream of
CD57 spillover, say, drawn as x+y-) has one leaning edge, which is the
separating edge of both axes: the lowest crossing on x at each height
and the highest on y at each column trace the same line (within
`fj.review$sloped.edge.min` for at least half the points). Such a gate
is one sloped separation, not two cuts: the axis whose population lies
below (sign "-") is dropped and the other separates, drawn against it.

## Usage

``` r
fj.diagonal.axis.dropped(gate.def)
```

## Arguments

- gate.def:

  2dsep gate definition drawn as one shape.

## Value

"x", "y" or `NULL` (also when both or neither side is "-").

## Details

Axis of a quadrant whose cut is the other axis's leaning edge
