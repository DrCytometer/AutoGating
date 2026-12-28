# Coherence Figure

Coherence of each state in two groups

## Usage

``` r
coherence.figure(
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

  States starred below this FDR of the difference.

## Value

A ggplot2 object, or `NULL` without results.
