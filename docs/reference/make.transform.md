# Make a Channel Transform

Returns the forward (raw to display) and inverse (display to raw)
functions for a Gating-ML 2.0 linear, logicle or log transform, or the
identity when `params` is `NULL` or has no recognised `id`.

## Usage

``` r
make.transform(params)
```

## Arguments

- params:

  Named list of transform parameters (see the file header of
  `transform.R`): `id`, `scale.t`, and `linear.a`,
  `logicle.w`/`logicle.m`/`logicle.a` or `log.m`.

## Value

A list with elements `forward` and `inverse`, each a vectorised function
of a numeric vector.

## Details

Build forward and inverse functions for one channel transform

## See also

[`read.transformation`](https://drcytometer.github.io/AutoGating/reference/read.transformation.md),
[`biexp.transform`](https://rdrr.io/pkg/AutoSpectral/man/biexp.transform.html)
