# Sample Batches

Batch of each sample

## Usage

``` r
sample.batches(fcs.setup, samples = fcs.setup$fcs.sample)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- samples:

  Sample names.

## Value

Character vector named by sample; stops when one has no batch.
