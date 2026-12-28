# Recommend for Types

Choose algorithms with known cell types

## Usage

``` r
recommend.for.types(gate.def, gate.defs, channel.map, types, table)
```

## Arguments

- gate.def:

  Gate definition, with its populations named.

- gate.defs:

  List of the model's gate definitions.

- channel.map:

  Named list or vector, channel to antigen.

- types:

  Named character vector, population key to cell type, of the
  populations of the model and of `gate.def`
  ([`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)).

- table:

  Expression table.

## Value

As
[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md).
