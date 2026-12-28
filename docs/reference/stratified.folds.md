# Stratified Folds

Folds for cross-validation

## Usage

``` r
stratified.folds(y, k, block = NULL)
```

## Arguments

- y:

  Class of each sample, or `NULL` for unstratified folds.

- k:

  Number of folds.

- block:

  Samples of one block stay in one fold (`NULL`: samples alone).

## Value

Fold of each sample.
