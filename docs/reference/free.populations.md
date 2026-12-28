# Free Gate Populations

The population the polygon keeps (the first whose region is not
"outside") and every population with region "outside" (the rest of the
gate's events), in gate order.

## Usage

``` r
free.populations(gate.def)
```

## Arguments

- gate.def:

  Gate definition.

## Value

Named character vector population -\> "inside" or "outside";
`c(in = "inside")` when the gate names no population.

## Details

Populations of a free gate
