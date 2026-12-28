# State Pair Figure

Scores of two immune states

## Usage

``` r
state.pair.figure(coherence, comparison, state.1, state.2)
```

## Arguments

- coherence:

  Result of
  [`state.coherence`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md).

- comparison:

  Comparison shown.

- state.1, state.2:

  States compared.

## Value

A ggplot2 object with one panel per group, or `NULL` when a state has no
features in use.
