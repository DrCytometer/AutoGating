# Wide Variance Table

Variance table with one row per feature

## Usage

``` r
variance.wide(table)
```

## Arguments

- table:

  Result of
  [`variance.table`](https://drcytometer.github.io/AutoGating/reference/variance.table.md).

## Value

`data.frame` with the label columns, then the false discovery rate
(where tested) and the percentage of variation of each term, ordered by
the false discovery rate of the group.
