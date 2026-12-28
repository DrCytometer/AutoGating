# Stepped Threshold

Threshold with a lower step on marked cells

## Usage

``` r
stepped.threshold(x, marker, threshold, floor)
```

## Arguments

- x:

  Values of the marker that is cut (CD45).

- marker:

  Values of the marker that shows the dim cells (CD11b).

- threshold:

  Threshold for the other cells.

- floor:

  Lowest value of `x` that counts as stained.

## Value

Knots of the threshold along `marker`, two rows on either side of the
marker's own threshold, or `NULL` where the marker does not separate two
populations or its positive cells do not reach below `threshold`.
