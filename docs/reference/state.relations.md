# State Relations

Coherence and network of immune states in one group

## Usage

``` r
state.relations(z, plan, network = TRUE)
```

## Arguments

- z:

  Matrix samples x features of standardised residuals.

- plan:

  List made by
  [`state.coherence`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md):
  w (features x states, the signs), pairs (list of matrices of allowed
  pairs with their sign), shared (state pairs with shared features and
  their weights).

- network:

  Also correlate the states.

## Value

List with coherence, pairs (used), r and n (states x states).
