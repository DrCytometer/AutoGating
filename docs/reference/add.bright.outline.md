# Add a Bright Outline

For gates with `gate.param$outline = "bright"` and populations that are
positive on both channels. Thresholds set by hand are kept as they are.

## Usage

``` r
add.bright.outline(gate.def, boundary, data, reference = NULL)
```

## Arguments

- gate.def:

  Effective gate definition.

- boundary:

  Boundary entries of the gate.

- data:

  Events of the parent.

- reference:

  Boundary entries calculated before, on all samples. They decide
  whether there is an ellipse; it is kept where these events give none,
  as in a sample with few cells.

## Value

The boundary entries; where the population lies apart, its entry has
`outlines` with one polygon for all tissues.

## Details

Add the ellipse of a bright population to a gate
