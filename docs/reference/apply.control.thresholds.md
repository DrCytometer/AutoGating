# Apply Control Thresholds

Goes through the gates in hierarchy order, so that the parent population
of each is the final one in the control too.

## Usage

``` r
apply.control.thresholds(model, result, gates, fcs.setup, ap, ts)
```

## Arguments

- model:

  Gating model.

- result:

  Gating result on the training events.

- gates:

  Names of the gates being trained.

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object.

- ts:

  Training set.

## Value

List with model (its gate definitions hold the thresholds) and result.

## Details

Set the thresholds that come from the controls
