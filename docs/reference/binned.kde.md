# Binned Kernel Density

Binned Gaussian kernel density

## Usage

``` r
binned.kde(x, grid, bw, max.refine = 2048L)
```

## Arguments

- x:

  Numeric vector.

- grid:

  Evenly spaced output grid.

- bw:

  Kernel bandwidth.

- max.refine:

  Largest refinement of the grid.

## Value

Density at `grid`, or `NULL` when the bandwidth is too small for the
range.
