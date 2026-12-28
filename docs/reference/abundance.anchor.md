# Abundance Anchor

Population that abundances are a share of

## Usage

``` r
abundance.anchor(gate.defs, kinds, cell.types)
```

## Arguments

- gate.defs:

  List of gate definitions.

- kinds:

  Table of
  [`population.kinds`](https://drcytometer.github.io/AutoGating/reference/population.kinds.md).

- cell.types:

  Table of
  [`map.cell.types`](https://drcytometer.github.io/AutoGating/reference/map.cell.types.md).

## Value

Key of the model's anchor
([`anchor.population`](https://drcytometer.github.io/AutoGating/reference/anchor.population.md)),
or of the viable cells when they are gated below it under a name that
says so; "root" when there is neither.
