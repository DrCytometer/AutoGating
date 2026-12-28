# Boundary Drift

Distance a recalculated boundary moved

## Usage

``` r
boundary.drift(gate.def, boundary, reference)
```

## Arguments

- gate.def:

  Effective gate definition.

- boundary, reference:

  Boundary entries.

## Value

Largest threshold shift (threshold gates; for a sloped threshold the
largest shift along it, over the other channel's range covered by either
boundary's knots) or centroid distance (polygon gates), in transformed
units; `NA` when not comparable.
