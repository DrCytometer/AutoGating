# Anchor Population

The population marked `anchor = TRUE`; else the viable population of the
deepest gate on a viability dye (its population on the dye's negative
side, or its only population); else the deepest singlets population;
else the population labelled "Cells". The anchor is the default
reference population for replicated thresholds and the default abundance
denominator.

## Usage

``` r
anchor.population(gate.defs, panel = NULL)
```

## Arguments

- gate.defs:

  List of gate definitions.

- panel:

  Optional panel, for dye lookup (see
  [`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

## Value

Population key `"gate/pop"`, or `NULL`.

## Details

Anchor population of a gate hierarchy
