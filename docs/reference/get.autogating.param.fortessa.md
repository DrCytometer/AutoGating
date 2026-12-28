# BD LSR Fortessa Autogating Parameters

Applies BD Fortessa-specific values to the base autogating parameter
list: the singlet scatter pair, figure axis limits and Gating-ML
transformation parameters. Called automatically by
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
when `cytometer = "fortessa"`.

## Usage

``` r
get.autogating.param.fortessa(ap)
```

## Arguments

- ap:

  Named list. The base parameter list returned by
  [`get.autogating.param.minimal()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.minimal.md).

## Value

Updated `ap` list with Symphony-specific values applied.

## Details

Instrument-specific parameter overrides for the BD Fortessa

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
