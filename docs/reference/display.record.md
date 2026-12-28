# Display Record

Display events of one gated sample

## Usage

``` r
display.record(gate.defs, result, data, channels, n.max = 20000L, seed = 0L)
```

## Arguments

- gate.defs:

  List of gate definitions.

- result:

  Gating result
  ([`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md)).

- data:

  Event matrix the result refers to.

- channels:

  Channels kept.

- n.max:

  Most events kept.

- seed:

  Seed of the subsample.

## Value

List with events (matrix), populations (population key -\> rows of
events) and n.total (events gated).
