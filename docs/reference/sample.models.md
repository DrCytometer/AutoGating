# Sample Models

Model of each sample

## Usage

``` r
sample.models(model, fcs.setup, samples)
```

## Arguments

- model:

  Gating model, or list of gating models named by batch.

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- samples:

  Sample names.

## Value

List with models (one, or one per batch) and of.sample (place of each
sample's model among them); stops when a sample's batch has no model.
