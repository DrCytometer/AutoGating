# Repeated Ancestor

Gate above that a threshold gate repeats

## Usage

``` r
fj.repeated.ancestor(gate.def, gate.defs)
```

## Arguments

- gate.def:

  Threshold gate definition with drawn shapes.

- gate.defs:

  All gate definitions.

## Value

Name of the closest gate above it drawn on the same threshold channels
with drawn edges within `fj.review$repeat.edge` of its own on every
channel, or `NULL`.
