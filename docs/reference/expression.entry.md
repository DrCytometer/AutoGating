# Expression Entry

Expected expression of a channel on a cell type

## Usage

``` r
expression.entry(table, cell.type, antigen)
```

## Arguments

- table:

  Expression table.

- cell.type:

  Cell type.

- antigen:

  Antigen of the channel; several, joined by "\_", when antigens told
  apart by lineage share a dye. The first with an entry for the cell
  type is used.

## Value

One row of `table`, or `NULL`.
