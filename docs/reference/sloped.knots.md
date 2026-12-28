# Sloped Knots

Fits the sloped threshold on one axis
([`fit.sloped.threshold`](https://drcytometer.github.io/AutoGating/reference/fit.sloped.threshold.md))
and multiplies each knot's threshold by the axis's threshold factor in
raw units. A rare-population threshold is closed off above its top knot
([`closed.off.knots`](https://drcytometer.github.io/AutoGating/reference/closed.off.knots.md));
a split boundary is given the zero of the other channel.

## Usage

``` r
sloped.knots(ctx, gate.def, axis, values, cond, algorithm, params, suffix)
```

## Arguments

- ctx:

  Calculation context (notes are added to it).

- gate.def:

  Gate definition.

- axis:

  `"x"` or `"y"`.

- values:

  Separation channel values.

- cond:

  Other channel values.

- algorithm:

  Threshold algorithm.

- params:

  Parameters of the axis.

- suffix:

  `""`, `".x"` or `".y"`.

## Value

Knots, or `NULL` (with a note) when there are too few events for a
sloped threshold.

## Details

Knots of a sloped threshold, multiplied by the threshold factor
