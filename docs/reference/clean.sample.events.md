# Clean Sample Events

Events of a sample after time QC

## Usage

``` r
clean.sample.events(fcs.setup, sample, ap)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- sample:

  Sample name.

- ap:

  Autogating parameter object.

## Value

List with data (events kept) and time.qc (one row, or `NULL` without
`ap$time.qc`).
