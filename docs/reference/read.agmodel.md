# Read .agmodel File

Reads a gating model saved by Honeychrome Automated Gating or by
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)
(format 1 or 2) into the R structure described in the file header of
`agmodel_io.R`. With a panel, the model's channels are renamed to the
panel's antigens: a channel matching a panel dye takes its antigen,
otherwise a channel whose `channel_map` antigen is in the panel takes
that antigen. Information about the model (untrained gates, repairs,
channels missing from the panel) is reported with
[`message()`](https://rdrr.io/r/base/message.html).

## Usage

``` r
read.agmodel(path, panel = NULL)
```

## Arguments

- path:

  Path to the `.agmodel` file.

- panel:

  Optional panel `data.frame` with `dye` and `antigen` columns (e.g.
  `fcs.setup$fcs.panel`).

## Value

Gating model (named list).

## Details

Read a Honeychrome gating model

## See also

[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md),
[`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)
