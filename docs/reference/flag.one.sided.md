# Flag One-Sided Gates

A threshold that misses its population can come to lie beyond all the
cells. The calculation succeeds, and so does the stability test, because
every half of the donors gives the same mistake. A calculated threshold
with less than `min.share` of the parent on one of its sides is
reported, and its gate flagged "one-sided" unless it has a flag already.
No threshold is changed. The flag asks for a look at the figure: a
marker that is truly absent from the parent, or on all of it, gives it
too.

## Usage

``` r
flag.one.sided(
  model,
  result,
  data,
  gates = names(result$boundaries),
  min.share = 0.001,
  min.parent = 1000L
)
```

## Arguments

- model:

  Gating model after
  [`record.training`](https://drcytometer.github.io/AutoGating/reference/record.training.md).

- result:

  Gating result on the training events
  ([`train.boundaries`](https://drcytometer.github.io/AutoGating/reference/train.boundaries.md)).

- data:

  Event matrix of the training set.

- gates:

  Names of the gates to report.

- min.share:

  Smallest share of the parent expected on either side.

- min.parent:

  Fewest cells in the parent; smaller ones are not judged.

## Value

The model.

## Details

Flag the gates with nearly all cells on one side of a threshold
