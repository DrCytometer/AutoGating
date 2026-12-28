# Pattern States

Immune states over-represented in a shape pattern

## Usage

``` r
pattern.states(patterns, matching, min.overlap = 2L)
```

## Arguments

- patterns:

  Shape pattern of each tested population (named by key; "" when not
  called).

- matching:

  Result of
  [`match.immune.states`](https://drcytometer.github.io/AutoGating/reference/match.immune.states.md).

- min.overlap:

  Fewest populations shared by a pattern and a state.

## Value

`data.frame` with pattern, immune_state, n.pattern, n.state, overlap,
fold (overlap over the overlap expected by chance), P.Value
(hypergeometric, more than expected), adj.P.Val and populations.
