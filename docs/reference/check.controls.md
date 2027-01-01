# Check Controls

Gates each control of the experiment file (`control` column, see
[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md))
with the trained model, that of its batch when there is one per batch.
For every threshold on a marker the control is negative for, it reports
the share of the control's cells above the threshold. These cells are
background, so the share estimates the false positives among the cells
of that parent population.

A threshold is flagged "high background" when more of the control's
cells lie above it than `max.above` allows; the count has to be larger
than chance explains (binomial test, p \< 0.05). "few cells" marks a
parent population with fewer than `min.events` cells in the control,
which is not judged. A threshold that
[`thresholds.from.controls`](https://drcytometer.github.io/AutoGating/reference/thresholds.from.controls.md)
set is marked "set from a control": its share shows what was asked for
and tests nothing.

For comparison the table gives the share of the training samples' cells
above the gate, and above the level that leaves `max.above` of the
control's cells above it. When the second share is much the larger, the
gate leaves out cells brighter than the control: it may be stricter than
it needs to be.

Polygon gates, and gates used as drawn, have no threshold and are not
checked.

## Usage

``` r
check.controls(fcs.setup, model, ap, max.above = 0.01, min.events = 200L)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- model:

  Gating model with trained boundaries, or a list of them named by batch
  ([`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)).

- ap:

  Autogating parameter object.

- max.above:

  Largest share of a control's cells accepted above a gate.

- min.events:

  Fewest cells of the parent population that are judged.

## Value

`data.frame` with one row per control and threshold: control, batch,
channel, gate, axis, parent, n.parent and n.above (the control's cells),
share.above, share.stained (share of the training samples' cells above
the gate), control.level (the display value that leaves `max.above` of
the control's cells above it), threshold, share.stained.control.level
and flag. Also written to `ap$control.filename` in `ap$statistics.dir`.
No rows without controls.

## Details

Check the gates with the control files

## See also

[`thresholds.from.controls`](https://drcytometer.github.io/AutoGating/reference/thresholds.from.controls.md)
