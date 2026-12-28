# Simplify Templates

Simplifies the polygon outlines in each gate's `template` and
`template.original` to within `ag.defaults$simplify.tolerance`
([`simplify.polygon`](https://drcytometer.github.io/AutoGating/reference/simplify.polygon.md)).
Outlines saved before conversions simplified them can hold many
thousands of vertices along edges that are straight on the plot.

## Usage

``` r
simplify.templates(gate.defs)
```

## Arguments

- gate.defs:

  List of gate definitions.

## Value

The gate definitions.

## Details

Simplify the outlines of shapes as drawn
