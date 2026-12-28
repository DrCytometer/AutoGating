# Sample Tissue

Tissues named by each sample

## Usage

``` r
sample.tissue(fcs.setup, samples = fcs.setup$fcs.sample)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- samples:

  Sample names.

## Value

Character vector named by sample: the tissues that the file and sample
name mention
([`detect.tissue`](https://drcytometer.github.io/AutoGating/reference/detect.tissue.md)),
separated by ";", or "".
