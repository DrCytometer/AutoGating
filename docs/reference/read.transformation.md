# Build Channel Transformations

Builds the Gating-ML 2.0 transform (see
[`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md))
for every panel channel: logicle for fluorescence channels, linear for
scatter channels and the identity for the time channel, starting from
the cytometer defaults in `ap$transform.defaults`. A per-experiment CSV
can override fluorescence or scatter channels. Two CSV layouts are
accepted, keyed by the `dye` column:

- Gating-ML parameters: any of `id`, `scale.t`, `linear.a`, `logicle.w`,
  `logicle.m`, `logicle.a`, `log.m`.

- FlowJo biex settings (`max.range`, `pos`, `neg`, `width`; `length` is
  ignored), converted with
  [`flowjo.biex.to.logicle`](https://drcytometer.github.io/AutoGating/reference/flowjo.biex.to.logicle.md).

A FlowJo workspace or a SpectroFlo experiment or worksheet can take the
place of the CSV: the fluorescence channels it has a scale for take that
scale
([`read.display.scales`](https://drcytometer.github.io/AutoGating/reference/read.display.scales.md)).

## Usage

``` r
read.transformation(
  transformation.filepath,
  fcs.panel,
  fcs.panel.scatter.idx,
  fcs.panel.lineage.idx,
  fcs.panel.activation.idx,
  ap,
  fcs.panel.time.idx = integer(0)
)
```

## Arguments

- transformation.filepath:

  Character or `NULL`. Path to the override CSV, or to a `.wsp`,
  `.wspt`, `.Expt` or `.WTML` file. `NULL` uses cytometer defaults
  throughout.

- fcs.panel:

  `data.frame`. Panel definition with columns `dye` and `antigen`.

- fcs.panel.scatter.idx:

  Integer vector. Scatter-channel row indices.

- fcs.panel.lineage.idx:

  Integer vector. Lineage-channel row indices.

- fcs.panel.activation.idx:

  Integer vector. Activation-channel row indices.

- ap:

  Autogating parameter object; uses `ap$transform.defaults`.

- fcs.panel.time.idx:

  Integer vector. Time-channel row indices (identity transform). Default
  none.

## Value

A list:

- `[[1]]`:

  Named list of forward functions (raw to display), keyed by antigen
  name.

- `[[2]]`:

  Named list of inverse functions, keyed by antigen.

- `[[3]]`:

  Named list of transform parameter lists, keyed by antigen.

## Details

Build forward and inverse transform lists for all panel channels

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md),
[`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md)
