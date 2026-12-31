# Stand-in Definition

CD8 T cells gated as the CD4- T cells are an example. Backgating uses
such a population with care (see `backgating.R`).

## Usage

``` r
is.stand.in(type, signs, known, db)
```

## Arguments

- type:

  Cell type, or `NA`.

- signs:

  Signs that its gate adds.

- known:

  Signs that the populations above guarantee, by plain marker.

- db:

  Gating rows.

## Value

`TRUE` when all `signs` are negative although the first definition of
the type in the database has a positive marker of its own.

## Details

Cell type told only by the missing marker of another type
