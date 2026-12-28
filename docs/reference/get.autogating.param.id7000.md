# Sony ID7000 Autogating Parameters

Applies Sony ID7000-specific values to the base autogating parameter
list: figure axis limits and Gating-ML transformation parameters. Called
automatically by
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
when `cytometer = "id7000"`.

## Usage

``` r
get.autogating.param.id7000(ap)
```

## Arguments

- ap:

  Named list. The base parameter list returned by
  [`get.autogating.param.minimal()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.minimal.md).

## Value

Updated `ap` list with ID7000-specific values applied.

## Details

Instrument-specific parameter overrides for the Sony ID7000

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
