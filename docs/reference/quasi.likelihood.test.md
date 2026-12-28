# Quasi-likelihood Counts Test

Negative-binomial generalised linear model of each population's events
with the log of the denominator as offset, tested by the
quasi-likelihood F test of edgeR (`glmQLFit`, `glmQLFTest`).

## Usage

``` r
quasi.likelihood.test(
  counts,
  denominators,
  group,
  contrasts,
  mode,
  pairing = NULL,
  covariates = NULL
)
```

## Arguments

- counts, denominators:

  Matrices samples x populations without missing values.

- group, contrasts, mode, pairing, covariates:

  See `moderated.test`.

## Value

Results as `moderated.test`: the standard error is the difference
divided by the signed root of F.

## Details

Quasi-likelihood test of event counts
