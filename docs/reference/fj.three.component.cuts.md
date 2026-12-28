# Three-component Cuts

The drawn edges that the imported threshold gates on the same population
or on one below it (the gate included) draw on each of the gate's
channels fall into clusters at least `fj.review$distinct.edge` apart.
With two or more, a gate whose edge lies in the lowest cluster is
offered the lower cut of a 3-component mixture, in the highest the upper
cut.

## Usage

``` r
fj.three.component.cuts(gate.def, gate.defs)
```

## Arguments

- gate.def:

  Imported threshold gate definition.

- gate.defs:

  All gate definitions.

## Value

Named list channel -\> "lower" or "upper".

## Details

Axes offered a 3-component mixture
