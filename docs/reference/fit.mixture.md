# Fit Gaussian Mixture

Expectation-maximisation with unequal variances, initialised from a
one-dimensional k-means started at evenly spaced quantiles; a variance
floor of 1e-6 is added as in scikit-learn.

## Usage

``` r
fit.mixture(x, n.components, tol = 0.001, max.iter = 200L)
```

## Arguments

- x:

  Numeric vector.

- n.components:

  Number of components.

- tol:

  Convergence tolerance on the mean log-likelihood.

- max.iter:

  Maximum EM iterations.

## Value

List with `mean`, `weight`, `sd`, `loglik` (total log-likelihood) and
`bic`.

## Details

Fit a one-dimensional Gaussian mixture
