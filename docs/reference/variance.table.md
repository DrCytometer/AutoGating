# Variance Table

Tests and shares of variation of every variable

## Usage

``` r
variance.table(
  values,
  group,
  pairing = NULL,
  block = NULL,
  individual = "Individual",
  covariates = NULL,
  meta = NULL
)
```

## Arguments

- values:

  Matrix samples x features on the scale tested.

- group:

  Group of each sample.

- pairing, block:

  The individual of each sample as a fixed term or as a random effect
  ([`resolve.pairing`](https://drcytometer.github.io/AutoGating/reference/resolve.pairing.md));
  at most one.

- individual:

  Name of that term.

- covariates:

  `data.frame` of covariates without missing values, or `NULL`.

- meta:

  Optional `data.frame` merged onto the table by feature.

## Value

`data.frame` with one row per feature and term: feature, term, test
("F", "LR" or ""), df1, df2, statistic, P.Value, adj.P.Val, partial.R2
(share of what the other terms leave that the term explains) and
variance.percent, with attribute notes.
