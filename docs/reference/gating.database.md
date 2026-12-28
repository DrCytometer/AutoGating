# Gating Database

Gating rows of the cell type database

## Usage

``` r
gating.database(species = "human")
```

## Arguments

- species:

  "human" or "mouse".

## Value

Data frame of the species' cell types with a gating definition, with row
names equal to `cell_type` and, as attribute `aliases`, their other
names
([`cell.type.aliases`](https://drcytometer.github.io/AutoGating/reference/cell.type.aliases.md)).
