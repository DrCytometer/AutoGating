# Variance Components

Restricted maximum likelihood fit of variance components

## Usage

``` r
variance.components(y, X, K)
```

## Arguments

- y:

  Values.

- X:

  Design matrix of the fixed terms (with the intercept).

- K:

  Named list of covariance matrices \\(Z Z'\\) of the random terms.

## Value

List with variance (one per random term, then Residuals), beta and
log.lik (restricted log-likelihood, up to a constant).
