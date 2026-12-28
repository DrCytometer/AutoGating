# Fit Elastic Net

Elastic net with its settings chosen by cross-validation

## Usage

``` r
fit.elastic.net(x, y, block, folds = 3L)
```

## Arguments

- x:

  Matrix samples x features.

- y:

  Numeric target.

- block:

  Block of each sample.

- folds:

  Inner folds.

## Value

List with predict (function of a matrix), coefficients, bias (intercept
and slope of the error of the cross-validated predictions on the target)
and setting (penalty and mix).
