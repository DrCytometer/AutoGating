# Write Transformation CSV

One row per scatter and fluorescence channel, keyed by dye, with the
Gating-ML columns read by
[`read.transformation`](https://drcytometer.github.io/AutoGating/reference/read.transformation.md)
(`transformation.filename` of
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)):
`id` (0 linear, 1 logicle, 2 log), `scale.t`, `linear.a`, `logicle.w`,
`logicle.m`, `logicle.a`, `log.m`.

## Usage

``` r
write.transformation.csv(fcs.setup, file)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- file:

  Output CSV path.

## Value

The table, invisibly.

## Details

Write the transforms of an experiment as a CSV file
