# Define and Train Gates

Builds the gating model (see
[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md))
and trains its boundaries:

1.  The gate definitions come from `model`, else from the `.agmodel`
    file `ap$model.filename`, else from the R gate files
    `ap$population.gates.filename` and `ap$activation.gates.filename`,
    converted by
    [`convert.gate.definitions`](https://drcytometer.github.io/AutoGating/reference/convert.gate.definitions.md).

2.  Stored boundaries are converted to the data's axis transforms
    ([`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)).

3.  Gates without a stored boundary (every gate when `retrain = TRUE`)
    are calculated on the pooled training events: `ap$events.per.sample`
    events drawn from each sample marked `gate.calculation` in the
    experiment file (every sample when none is marked). Gates with a
    stored boundary are applied as they are.

The model's transforms are set to the data's, and its training summary
records the samples and events used. With `ap$stability.splits` above 0
and at least two donors, the gates are also trained on halves of the
donors
([`gate.stability`](https://drcytometer.github.io/AutoGating/reference/gate.stability.md));
gates that depend on the donors keep their boundary, are named in a
message and are flagged `"unstable"` in the training summary, which
stores the table as `stability`. Tail thresholds of populations with
fewer than `ap$borrow.below` events are calculated on the nearest larger
population above
([`borrow.thresholds`](https://drcytometer.github.io/AutoGating/reference/borrow.thresholds.md)).
[`set.tail.fraction`](https://drcytometer.github.io/AutoGating/reference/set.tail.fraction.md)
sets how strict the tail thresholds of the whole model are. Algorithms
chosen from the expected expression are changed where the cells turn out
mostly positive, nearly negative or in two parts
([`population.shape`](https://drcytometer.github.io/AutoGating/reference/population.shape.md)).
A model with `metadata$backgating = TRUE`, as
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
makes them, is checked with the populations it finds, and gates that cut
into them are moved
([`backgate`](https://drcytometer.github.io/AutoGating/reference/backgate.md)).
Gates that depend on a flagged gate are flagged `"upstream"`. Thresholds
set to come from a control file
([`thresholds.from.controls`](https://drcytometer.github.io/AutoGating/reference/thresholds.from.controls.md))
are taken from it again. With `ap$figure.training`, each gate is drawn
on the pooled training events in `ap$figure.dir/training`
([`write.gate.figures`](https://drcytometer.github.io/AutoGating/reference/write.gate.figures.md)).
Save the model for Honeychrome with
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md),
or edit it in
[`autogating.app`](https://drcytometer.github.io/AutoGating/reference/autogating.app.md).

## Usage

``` r
define.gates(fcs.setup, ap, model = NULL, retrain = FALSE)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object returned by
  [`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md).

- model:

  Optional gating model to train or reuse.

- retrain:

  Logical. Recalculate every gate, including those with a stored
  boundary. Default `FALSE`.

## Value

Gating model with trained boundaries.

## Details

Build and train the gating model of an experiment

## See also

[`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md),
[`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md),
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md),
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md),
[`convert.gate.definitions`](https://drcytometer.github.io/AutoGating/reference/convert.gate.definitions.md),
[`train.boundaries`](https://drcytometer.github.io/AutoGating/reference/train.boundaries.md)
