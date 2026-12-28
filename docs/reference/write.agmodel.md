# Write .agmodel File

Writes a gating model as a format-2 `.agmodel` file that Honeychrome
Automated Gating opens. With a panel, channels named by antigen are
written under their dye names (the FCS `$PnN` names Honeychrome uses),
and `channel_map` maps each dye to its antigen. Numbers are written with
17 significant digits, so they read back exactly. The file is written
beside `path` and then moved into place.

## Usage

``` r
write.agmodel(model, path, panel = NULL)
```

## Arguments

- model:

  Gating model (see
  [`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md),
  [`new.agmodel`](https://drcytometer.github.io/AutoGating/reference/new.agmodel.md)).

- path:

  Output path.

- panel:

  Optional panel `data.frame` with `dye` and `antigen` columns.

## Value

`path`, invisibly.

## Details

Write a gating model for Honeychrome

## See also

[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md)
