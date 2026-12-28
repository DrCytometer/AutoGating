# Default Axis Crop

`tail`, `robust_tail` and `blend` use the events below the negative
population's peak, so they start uncropped; other algorithms drop the
lowest 1\\

## Usage

``` r
default.axis.lo(algorithm)
```

## Arguments

- algorithm:

  Character algorithm name.

## Value

Numeric fraction of the range.

## Details

Default lower crop of a threshold calculation
