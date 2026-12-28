# Resolve Line

Resolve a cell type and the populations above it on a panel

## Usage

``` r
resolve.line(type, db, stained)
```

## Arguments

- type:

  Cell type.

- db:

  Gating rows.

- stained:

  Stained channels.

## Value

Named character vector cell type to definition, from the top, without
the optional populations that cannot be gated; `NULL` when a population
that is not optional cannot be gated.
