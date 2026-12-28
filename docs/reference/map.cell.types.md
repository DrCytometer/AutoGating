# Map Cell Types

A population is recognised by its label joined to the cell type of its
nearest recognised ancestor ("CD8" and "Tcm": CD8 Tcm), else by its
label or name alone. A name of another lineage than the ancestors' is
refused, so that a B cell gate called "Memory" is not taken for memory T
cells.

## Usage

``` r
map.cell.types(kinds, chosen = NULL)
```

## Arguments

- kinds:

  Table of
  [`population.kinds`](https://drcytometer.github.io/AutoGating/reference/population.kinds.md).

- chosen:

  Named character vector, population key to cell type ("" for none), for
  populations whose cell type is given.

## Value

Data frame with key, cell_type (`NA` when not recognised), lineage and
method ("chosen", "name", "name with parent", "other lineage" or
"none"); row names are the keys.

## Details

Cell types of the phenotype populations
