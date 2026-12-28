# Model Statistics

Least squares fit of every feature on the samples where it is measured;
with `covariance`, generalised least squares.

## Usage

``` r
model.fit(y, x, covariance = NULL)
```

## Arguments

- y:

  Matrix features x samples.

- x:

  Design matrix.

- covariance:

  Correlation matrix of the samples, or `NULL`.

## Value

List with coefficients, unscaled standard errors u (features x columns
of `x`; `NA` where not estimable), s2 and df.

## Details

Statistics of one linear model
