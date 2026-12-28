# Moderate Statistics

Moderated t statistics

## Usage

``` r
moderate.statistics(b, u, s2, df, statistic = "signed.log10p")
```

## Arguments

- b, u:

  Matrices features x fits of the coefficient and its unscaled standard
  error.

- s2, df:

  Residual variances and degrees of freedom, as b.

- statistic:

  Ranking statistic, "signed.log10p" or "moderated.t".

## Value

List of matrices b, t, df (total) and r (ranking statistic).
