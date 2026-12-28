# Outlying Negatives

Whether outliers below the negatives displace the tail threshold

## Usage

``` r
fj.outlying.negatives(values)
```

## Arguments

- values:

  List of numeric vectors, one per population.

## Value

TRUE when, in any of them, `threshold.tail` lies more than
`fj.review$outlier.ratio` times as far above the negatives' peak as
`threshold.robust.tail`.
