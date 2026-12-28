# State Network Figure

Network of immune states in two groups

## Usage

``` r
state.network.figure(
  coherence,
  comparison = coherence$comparisons[1L],
  fdr.threshold = 0.05
)
```

## Arguments

- coherence:

  Result of
  [`state.coherence`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md).

- comparison:

  Comparison shown.

- fdr.threshold:

  Edges are drawn below this FDR.

## Value

A ggplot2 object with the states that have features in use, or `NULL`
with fewer than two.
