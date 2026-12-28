# Replicate Origin Gates

A gate whose markers are all in `ag.origin.markers` becomes a copy of
the gate on the same markers that is highest among the populations above
it.

## Usage

``` r
replicate.origin.gates(gate.defs, origin)
```

## Arguments

- gate.defs:

  List of gate definitions.

- origin:

  Channels from
  [`origin.channels`](https://drcytometer.github.io/AutoGating/reference/origin.channels.md).

## Value

The gate definitions.

## Details

Copy genotype and injected antibody gates from the population above
