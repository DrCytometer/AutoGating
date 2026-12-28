# Effective Gate Definition

For a `"replicate"` gate, the origin's type, axes and populations under
the replicate's own name and parent (following chains of replicates);
other gates are returned unchanged.

## Usage

``` r
effective.gate.def(gate.def, by.name)
```

## Arguments

- gate.def:

  Gate definition.

- by.name:

  Named list of all gate definitions.

## Value

Gate definition.

## Details

Effective definition of a replicate gate
