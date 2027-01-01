# Time QC Channels

Channels time QC looks at

## Usage

``` r
# S3 method for class 'qc.channels'
time(fcs.setup)
```

## Arguments

- fcs.setup:

  List returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

## Value

List: `signal` (scatter and fluorescence) and `time` (`NULL` without a
Time channel).
