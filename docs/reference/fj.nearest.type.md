# Nearest Type

Cell type of a gate's parent

## Usage

``` r
fj.nearest.type(gate.def, gate.defs, types)
```

## Arguments

- gate.def:

  Gate definition.

- gate.defs:

  All gate definitions.

- types:

  Named character vector, population key to cell type.

## Value

List with parent (cell type of the parent population, `NA` when not
recognised) and near (that of the nearest recognised population from the
parent upwards, or `NA`).
