# Mirrored Share

Negative cells are taken as symmetric about their peak, so as many of
them lie above a cut as lie below its mirror image.

## Usage

``` r
mirrored.share(x, peak, cut)
```

## Arguments

- x:

  Numeric vector.

- peak:

  Peak of the negative cells.

- cut:

  Cut above the peak.

## Value

Number between 0 (all cells above the cut are positive) and 1 (none need
be); 1 for a cut at or below the peak.

## Details

Share of the cells above a cut that the mirrored lower side explains
