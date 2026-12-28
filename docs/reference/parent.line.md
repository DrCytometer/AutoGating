# Parent Line

Parent populations of a gate with their cell types

## Usage

``` r
parent.line(gate.def, gate.defs, types)
```

## Arguments

- gate.def:

  Gate definition, with its populations named.

- gate.defs:

  List of the model's gate definitions.

- types:

  Named character vector, population key to cell type, of the
  populations of the model and of `gate.def`
  ([`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)).

## Value

Named character vector, population key to cell type, nearest first.
