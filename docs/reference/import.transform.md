# Import Transforms

Puts the fluorescence channels of a setup on the display scales stored
in a FlowJo workspace or a SpectroFlo experiment or worksheet
([`read.display.scales`](https://drcytometer.github.io/AutoGating/reference/read.display.scales.md)),
and re-expresses the events on them. Prefer these scales, which someone
has looked at, to widths fitted to the events;
[`auto.transform`](https://drcytometer.github.io/AutoGating/reference/auto.transform.md)
with `channels` fits the channels the file has no scale for, which a
message names.
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
and
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
convert a model's boundaries to these transforms
([`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)).

The file can also be given as `transformation.filename` of
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md).

## Usage

``` r
import.transform(fcs.setup, scales, source = NULL, channels = NULL)
```

## Arguments

- fcs.setup:

  Setup from
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- scales:

  Path to the file, or scales from
  [`read.display.scales`](https://drcytometer.github.io/AutoGating/reference/read.display.scales.md).

- source:

  Passed to
  [`read.display.scales`](https://drcytometer.github.io/AutoGating/reference/read.display.scales.md)
  with a path.

- channels:

  Channels to change (default every fluorescence channel).

## Value

The setup with `fcs.expr.data` and `ap$transform`, `ap$transform.inv`
and `ap$transform.params` replaced on the matched channels.

## Details

Use the display scales of a FlowJo or SpectroFlo file
