# Population Cell Types

Matches population names to the cell types of the expression table, by
name or by an alias (`inst/extdata/cell_type_aliases.csv`); case,
punctuation, accents and a final "cells" are ignored. Viable cells count
as leukocytes, for panels without CD45.

## Usage

``` r
population.cell.types(
  gate.defs,
  cell.types = NULL,
  table = marker.expression(species = species),
  species = "human"
)
```

## Arguments

- gate.defs:

  List of gate definitions.

- cell.types:

  Optional named character vector, population key to cell type, for
  populations whose name does not say what they are.

- table:

  Expression table.

- species:

  Species of the cell types, "human" or "mouse".

## Value

Named character vector, population key to cell type, of the populations
recognised.

## Details

Cell types of a model's populations
