# Batch Setup

Setup of one batch

## Usage

``` r
batch.setup(fcs.setup, batch)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- batch:

  Batch name.

## Value

`fcs.setup` with the training samples and the controls of that batch
only; stops when none of its samples is a training sample.
