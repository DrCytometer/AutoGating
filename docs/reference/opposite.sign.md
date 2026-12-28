# Opposite Sign

Sign of the cells that are not a cell type

## Usage

``` r
opposite.sign(type, db, stained, known)
```

## Arguments

- type:

  Cell type of the database.

- db:

  Gating rows.

- stained:

  Stained channels.

- known:

  Signs of the populations above, named by plain marker.

## Value

The opposite of the one sign that separates `type` from those
populations, such as "TCRgd-" for gd T cells, or `NA` when it takes more
than one marker.
