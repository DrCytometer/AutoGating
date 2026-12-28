# Share Prior

Prior counts that are the same share of every denominator

## Usage

``` r
share.prior(d, mean.d = NULL)
```

## Arguments

- d:

  Matrix of denominators (samples x features).

- mean.d:

  Mean denominator per feature, or `NULL` for the column means of the
  positive, finite denominators.

## Value

Matrix `0.5 * d / mean.d`; `NA` where `d` is not positive.
