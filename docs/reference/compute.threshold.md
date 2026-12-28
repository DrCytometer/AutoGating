# Compute Threshold

Run a threshold algorithm

## Usage

``` r
compute.threshold(x, algorithm, params = list())
```

## Arguments

- x:

  Numeric vector (transformed scale).

- algorithm:

  One of `ag.threshold.algorithms`; unknown names use `"tail"`.

- params:

  Named list: `tail.fraction`, `mixture.components`, `mixture.cut`
  ("separate" cuts between two components only where they are clearly
  apart, see
  [`threshold.separate`](https://drcytometer.github.io/AutoGating/reference/threshold.separate.md)).

## Value

Numeric threshold.
