# Read Sample Events

Reads one sample's FCS file with
[`readFCS`](https://rdrr.io/pkg/AutoSpectral/man/readFCS.html), keeping
only the panel channels (raw values, no truncation at `$PnR`), applies
the compensation of the setup if there is one, then transforms every
channel onto the display scale with the setup's current transforms
(`fcs.setup$ap$transform`).

## Usage

``` r
read.sample.events(fcs.setup, sample)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- sample:

  Sample name.

## Value

Numeric matrix, every event of the sample x `fcs.marker`, on the display
scale, without row names.

## Details

Read the events of one sample

## See also

[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md),
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
