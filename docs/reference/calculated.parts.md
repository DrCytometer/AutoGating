# Calculated Parts

Parts of a gate that are calculated from events

## Usage

``` r
calculated.parts(gate.def)
```

## Arguments

- gate.def:

  Gate definition.

## Value

Named list: `x` and `y` for the axes of a threshold gate, `shape` for a
polygon gate, each with `algorithm` and `population` (key of the
reference population its threshold is calculated on, `NULL` for the
gate's parent). Thresholds set by hand or copied from another gate,
imported shapes and replicate gates are left out.
