# Time QC Proposals

Samples with a proposed second cut

## Usage

``` r
# S3 method for class 'qc.proposals'
time(fcs.setup, ap, progress = NULL)
```

## Arguments

- fcs.setup:

  List returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object.

- progress:

  Optional function, called with the number and the name of each sample
  before it is checked.

## Value

List named by sample: summary and bins of
[`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md),
without the second cut made, for the samples it is proposed for.
