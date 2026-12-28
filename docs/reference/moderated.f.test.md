# Moderated F Test

Moderated F test of several columns

## Usage

``` r
moderated.f.test(values, X, columns)
```

## Arguments

- values:

  Matrix samples x features.

- X:

  Design matrix.

- columns:

  Columns tested.

## Value

List with fit
([`limma::eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html)), F, df1,
df2, P.Value and R2 (partial R-squared).
