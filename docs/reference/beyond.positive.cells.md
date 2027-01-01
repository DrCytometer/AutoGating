# Beyond Positive Cells

Fits two normal distributions to the cells. They count as two groups
when each holds enough cells and the density of the fit falls between
their means.

## Usage

``` r
beyond.positive.cells(x, threshold)
```

## Arguments

- x:

  Values of a population.

- threshold:

  Threshold taken from another population.

## Value

`TRUE` when `x` has two groups and `threshold` is above the mean of the
brighter one.

## Details

Whether a threshold lies beyond the positive cells
