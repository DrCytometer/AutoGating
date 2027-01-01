# Time QC Figure

Flow rate and signal shift over one acquisition

## Usage

``` r
# S3 method for class 'qc.figure'
time(q, title = NULL)
```

## Arguments

- q:

  Result of
  [`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md).

- title:

  Title, usually the sample.

## Value

A `ggplot`: per bin, the flow rate relative to its median and the
largest shift of any channel. Bins that are removed are shaded red,
those of a second cut that was not made amber.
