# Cytek Aurora Autogating Parameters

Applies Cytek Aurora-specific values to the base autogating parameter
list: figure axis limits and Gating-ML transformation parameters. Called
automatically by
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
when `cytometer = "aurora"`.

## Usage

``` r
get.autogating.param.aurora(ap)
```

## Arguments

- ap:

  Named list. The base parameter list returned by
  [`get.autogating.param.minimal()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.minimal.md).

## Value

Updated `ap` list with Aurora-specific values applied.

## Details

Instrument-specific parameter overrides for the Cytek Aurora

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
