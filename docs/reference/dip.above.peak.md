# Dip Above Peak

Lowest dip in the density above a peak

## Usage

``` r
dip.above.peak(x, peak)
```

## Arguments

- x:

  Numeric vector.

- peak:

  Peak of the negative cells.

## Value

Position of the dip, or `NA` when no further peak rises
`ag.shape$dip.rise` times above one, or fewer than `ag.shape$dip.above`
of the cells lie beyond it.
