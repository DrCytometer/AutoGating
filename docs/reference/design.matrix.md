# Design Matrix

Intercept; one indicator per non-baseline group (in order of first
appearance); one indicator per pairing level except the first (sorted);
covariates, numeric ones centred, others as indicators of every level
except the first (sorted). Covariates constant over the samples, or
within every pairing level, are dropped. Stops naming the term that
makes the design rank-deficient.

## Usage

``` r
design.matrix(group, baseline, pairing = NULL, covariates = NULL)
```

## Arguments

- group:

  Group of each sample.

- baseline:

  Baseline group.

- pairing:

  Pairing level of each sample, or `NULL`.

- covariates:

  `data.frame` of covariates, or `NULL`.

## Value

Matrix with an attribute group.columns (group -\> column).

## Details

Design matrix of a comparison
