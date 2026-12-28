# Boundary Shape

Always `"straight"` for gates other than threshold gates, for imported
gates and for a 1dsep gate drawn as a histogram. The names `"hinge"` and
`"curve"` of an earlier form of the sloped threshold read as `"sloped"`.

## Usage

``` r
boundary.shape(gate.def, axis = "x")
```

## Arguments

- gate.def:

  Gate definition.

- axis:

  `"x"` or `"y"`.

## Value

`"straight"` or `"sloped"`.

## Details

Shape of one threshold of a gate
