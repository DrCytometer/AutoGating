# Anchor Line

The anchor is the population selected by the last clean-up gate: a gate
with a single population, that is either a drawn region (scatter,
singlets) or a threshold on one marker (viability, CD45), with only such
gates above it.

## Usage

``` r
anchor.line(gate.def, by.name)
```

## Arguments

- gate.def:

  Gate definition with a parent.

- by.name:

  Named list of gate definitions.

## Value

List of `c(gate, population)`, anchor first, parent last.

## Details

Populations from the anchor down to the parent of a gate
