# Ridge Logistic Regression

Logistic regression with a ridge penalty

## Usage

``` r
ridge.logistic(x, y, w, penalty = 1)
```

## Arguments

- x:

  Scaled matrix samples x features.

- y:

  Logical, the positive class.

- w:

  Weight of each sample.

- penalty:

  Weight of half the sum of the squared coefficients.

## Value

Coefficients, intercept first (not penalised).
