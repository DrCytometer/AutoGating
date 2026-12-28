# Record Stability

Store the stability of the trained gates in a model

## Usage

``` r
record.stability(model, ts, gates, n.splits)
```

## Arguments

- model:

  Gating model after
  [`record.training`](https://drcytometer.github.io/AutoGating/reference/record.training.md).

- ts:

  Training set
  ([`training.set`](https://drcytometer.github.io/AutoGating/reference/training.set.md)).

- gates:

  Names of the gates to report.

- n.splits:

  Largest number of splits of the donors; 0 for none.

## Value

The model with `training.summary$stability` (one entry per row of
[`gate.stability`](https://drcytometer.github.io/AutoGating/reference/gate.stability.md))
and the flags of its unstable gates.
