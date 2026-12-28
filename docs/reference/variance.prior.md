# Variance Prior

The scaled inverse chi-squared prior of Smyth (2004), fitted to each
column on its own.

## Usage

``` r
variance.prior(s2, df)
```

## Arguments

- s2, df:

  Matrices features x fits of residual variances and degrees of freedom.

## Value

List with d0 and s0, one per column.

## Details

Prior variance of moderated statistics
