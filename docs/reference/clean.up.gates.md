# Clean-Up Gates

The gates from all events down to the viable cells, or to the single
cells or cells in a panel without a viability dye, as
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
makes them.

## Usage

``` r
clean.up.gates(fcs.setup)
```

## Arguments

- fcs.setup:

  Setup from
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

## Value

List of gate definitions, or `NULL` when the panel has no scatter
channels to gate on.

## Details

Scatter and viability gates of a panel
