# Signs to Cell Type

Cell type defined by a set of signs

## Usage

``` r
signs.cell.type(known, base, above, db)
```

## Arguments

- known:

  Signs of the population, named by plain marker.

- base:

  Signs of the nearest population above that is a cell type.

- above:

  That cell type, or "".

- db:

  Gating rows.

## Value

A cell type gated from `above` (or from the optional populations below
it) one of whose definitions holds exactly the signs that `above` does
not have, or `NA`.
