# Offered In

Whether a cell type is offered for the tissues of an experiment

## Usage

``` r
offered.in(lives.in, tissue = NULL)
```

## Arguments

- lives.in:

  Tissue of each cell type
  ([`tissue.of`](https://drcytometer.github.io/AutoGating/reference/tissue.of.md)):
  "" for those found anywhere, "Tissue" for those found in any tissue
  but blood.

- tissue:

  Tissues of the samples (names of `ag.tissue.words`), with "Tissue" for
  one of unknown kind; `NULL` when not known.

## Value

Logical vector.
