# Peak Nearest Zero

Of the density peaks at least `min.height` as high as the highest, the
one nearest zero. The density is a 512-bin histogram smoothed with a
Gaussian kernel, as in Honeychrome's `_peak_nearest_zero`.

## Usage

``` r
peak.nearest.zero(y, min.height = ag.defaults$robust.w.peak.min)
```

## Arguments

- y:

  Numeric vector of finite values that are not all equal.

- min.height:

  Smallest height of a peak, as a fraction of the highest.

## Value

Position of the peak.

## Details

Density peak nearest zero
