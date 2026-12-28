# Clean Lymphocytes

Lymphocytes without the markers of other lineages

## Usage

``` r
clean.lymphocytes(found)
```

## Arguments

- found:

  Named list marker -\> logical vector of its cells.

## Value

`found`: the B cells without a T cell and a myeloid marker, the T cells
without a B cell and a myeloid marker and with CD3 where that is among
the markers. Each lineage is told by its first marker there is.
