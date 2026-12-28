# Backgate

Trains the gates, looks at every population on the markers of the gates
above it, and moves the thresholds that cut into the populations below
them. The gates are then trained again and checked again, until nothing
moves or `max.rounds` is reached. The method is described at the top of
`backgating.R`.

Gates drawn by hand, thresholds set by hand and replicated gates are not
moved. The moves are kept in the gate definitions
(`gate.param$threshold.shift.x` and `.y`, display scale) and are added
to the calculated threshold whenever the gate is calculated. Earlier
moves of the gates in `gates` are discarded first.

The ellipse of a small population
([`add.bright.outline`](https://drcytometer.github.io/AutoGating/reference/add.bright.outline.md))
is drawn after the last round and moves no threshold.

Models from
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
have `metadata$backgating = TRUE`, and
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
then trains them with this function; set it to `FALSE` to train without.

## Usage

``` r
backgate(
  model,
  data,
  transforms = model$transforms,
  done = NULL,
  borrow.below = 0L,
  max.rounds = ag.backgate$max.rounds,
  tissue = NULL
)
```

## Arguments

- model:

  Gating model.

- data:

  Event matrix on the display scale.

- transforms:

  Named list channel -\> transform parameters.

- done:

  Named list of stored boundaries: gates that are applied as they are.

- borrow.below:

  See
  [`train.boundaries`](https://drcytometer.github.io/AutoGating/reference/train.boundaries.md).

- max.rounds:

  Largest number of rounds.

- tissue:

  Tissue of each event (see
  [`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md)).

## Value

List: `model` with the moves in its gate definitions, `result` as from
[`train.boundaries`](https://drcytometer.github.io/AutoGating/reference/train.boundaries.md),
`moves` and `checks`. `moves` has one row per moved threshold: `gate`,
`channel`, `move`, the `population` that had lost most, and the
fractions `lost.before` and `lost.after`. `checks` has the last check of
every threshold and population.

## Details

Train a gating model and correct its gates by backgating

## See also

[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
