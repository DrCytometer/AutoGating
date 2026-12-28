# Collapse Features

Features that repeat another

## Usage

``` r
collapse.features(values)
```

## Arguments

- values:

  Matrix samples x features.

## Value

Data frame with, for each feature, kept (the feature that represents it:
itself, an earlier one with the same values, or an earlier one with the
values negated; "" when it is constant) and orientation (-1 when
negated, else 1).
