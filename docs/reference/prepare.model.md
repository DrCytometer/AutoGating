# Prepare Model

Converts stored boundaries to the data's axis transforms
([`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)),
sets the model's transforms and channel map to the data's, and gives
every gate an application mode. Stops when a gate needs a channel the
data do not have.

## Usage

``` r
prepare.model(model, fcs.setup)
```

## Arguments

- model:

  Gating model.

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

## Value

List with `model` and `messages`.

## Details

Fit a gating model to an experiment's data
