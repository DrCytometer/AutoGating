# Moderated Fit

Moderated fit of one set of samples, read out for each contrast

## Usage

``` r
moderated.fit(
  values,
  group,
  contrasts,
  pairing = NULL,
  block = NULL,
  covariates = NULL
)
```

## Arguments

- values:

  Matrix samples x features.

- group:

  Group of each sample.

- contrasts:

  List of c(baseline, other), one baseline.

- pairing, block:

  Fixed pairing or random-effect individual, or `NULL`.

- covariates:

  `data.frame` or `NULL`.

## Value

`data.frame` with feature, comparison, logFC, SE, df.total, AveExpr, t,
plus attribute note (random-effect correlation).
