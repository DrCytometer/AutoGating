# Align Model Channels

Match the channels of a model to a panel

## Usage

``` r
align.model.channels(model, panel)
```

## Arguments

- model:

  Gating model read without a panel
  ([`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md)).

- panel:

  Panel `data.frame` (dye, antigen, type).

## Value

`data.frame`, one row per channel used by a gate: channel and antigen in
the model, `match` (antigen of the panel, `NA` when none), `method`
("exact", "antigen", "ambiguous", "channel", "fuzzy" or `NA`) and
`note`.
