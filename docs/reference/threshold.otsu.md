# Otsu Threshold

The 256-bin histogram split that maximises the between-class variance;
the threshold is the upper edge of the split bin.

## Usage

``` r
threshold.otsu(x, n.bins = 256L)
```

## Arguments

- x:

  Numeric vector.

- n.bins:

  Number of histogram bins.

## Value

Numeric threshold.

## Details

Otsu threshold
