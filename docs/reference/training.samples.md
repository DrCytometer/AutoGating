# Training Samples

Samples the gates are trained on

## Usage

``` r
training.samples(fcs.setup)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

## Value

The samples marked in `gate.calculation`, or every sample that is not a
control when none is marked.
