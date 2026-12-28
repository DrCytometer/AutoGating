# Imported Gate Boundary

Shapes as drawn are returned as they are; imported threshold gates keep
their thresholds and have their rectangles redrawn to the axis limits.

## Usage

``` r
calc.imported(data, gate.def, ctx)
```

## Arguments

- data:

  Matrix of the parent population's events (transformed), columns named
  by channel.

- gate.def:

  Gate definition (effective definition for replicate gates, see
  [`effective.gate.def`](https://drcytometer.github.io/AutoGating/reference/effective.gate.def.md)).

- ctx:

  Calculation context
  ([`gate.context`](https://drcytometer.github.io/AutoGating/reference/gate.context.md)).

## Value

Named list of boundary entries.

## Details

Boundary of an imported gate
