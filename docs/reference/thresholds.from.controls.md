# Thresholds from Controls

Places the thresholds of chosen gates so that `fraction` of the
control's cells in the parent population lies above them. Only the axes
on a marker that a control is negative for change; the gates that depend
on them are calculated again. The choice is stored with the gate, so
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
and
[`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)
take it from the controls again whenever they train the gate, each batch
from its own controls. A batch without a control for the marker gets the
threshold calculated from its cells, with a message.

With several controls for a marker, the median of their thresholds is
used. A control needs at least `5 / fraction` cells in the parent
population (1000 at the default), so that at least five cells fix the
threshold.

A control that sets a gate can no longer test it, and one control sets
the gate for every sample trained with it. Use this for markers without
a visible gap between negative and positive cells. For the others, keep
the calculated threshold and test it with
[`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md).

## Usage

``` r
thresholds.from.controls(fcs.setup, model, ap, gates, fraction = 0.005)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- model:

  Gating model with trained boundaries.

- ap:

  Autogating parameter object.

- gates:

  Names of the gates.

- fraction:

  Share of the control's cells above the threshold.

## Value

The gating model, trained.

## Details

Take thresholds from the control files

## See also

[`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md)
