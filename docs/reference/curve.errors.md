# Curve Standard Errors

Standard error of fitted curves

## Usage

``` r
curve.errors(values, X, contrasts, s2)
```

## Arguments

- values:

  Matrix samples x features.

- X:

  Design matrix.

- contrasts:

  Function giving, for the samples a feature was measured in, a list
  with columns (of X), C (grid x columns) and extra (variance added, in
  units of the residual variance).

- s2:

  Moderated variance of each feature.

## Value

Matrix features x grid.
