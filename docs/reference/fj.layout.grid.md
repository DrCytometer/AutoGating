# FlowJo Layout Grid

Cells of an `fj.layout$grid`-square grid over the shapes' joint extent,
clipped to the display range `fj.layout$display` (open rectangle sides
reach far beyond it), and the cells each shape covers.

## Usage

``` r
fj.layout.grid(polys)
```

## Arguments

- polys:

  List of closed polygons (n x 2 matrices).

## Value

List with n, lo, hi (grid limits), sums (per shape, cumulative cover
counts with a leading zero row and column; rows run along y, columns
along x), drawn (cells covered per shape) and union (cumulative counts
of the cells any shape covers); `NULL` when a shape is not a polygon or
the extent is empty.

## Details

Grid of sibling shapes for their layout
