# Axes with Tail

Axes whose threshold depends on the tail fraction

## Usage

``` r
axes.with.tail(gate.def, boundary = NULL)
```

## Arguments

- gate.def:

  Effective gate definition.

- boundary:

  Boundary entries of the gate, if calculated: a sloped threshold counts
  only where the calculation gave one, as it can fall back to a straight
  one.

## Value

Character vector of axes. Thresholds set by hand or copied from another
gate are left out.
