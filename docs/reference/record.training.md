# Record Training

Store a training run in a model

## Usage

``` r
record.training(model, result, ts)
```

## Arguments

- model:

  Gating model.

- result:

  Gating result on the training events
  ([`train.boundaries`](https://drcytometer.github.io/AutoGating/reference/train.boundaries.md)).

- ts:

  Training set
  ([`training.set`](https://drcytometer.github.io/AutoGating/reference/training.set.md)).

## Value

The model with the trained boundaries and its training summary (samples,
events per sample, seed, status of each gate).
