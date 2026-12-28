# Name to Cell Type

Compares the name with the database and the aliases
([`plain.name`](https://drcytometer.github.io/AutoGating/reference/plain.name.md)),
then with the lineage of the population above added ("Tcm" below CD4 T
cells is "CD4 Tcm", "Naive" below B cells "Naive B cell"). Text in
brackets is ignored when the whole name is not known.

## Usage

``` r
name.cell.type(name, above, db)
```

## Arguments

- name:

  Population name.

- above:

  Cell type of the nearest population above, or "".

- db:

  Gating rows.

## Value

Cell type with a gating definition, or `NA`.

## Details

Cell type that a population name means
