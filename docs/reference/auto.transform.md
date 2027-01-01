# Auto-Transform

Sets the logicle width W of every logicle channel of a setup from its
own events
([`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md)
on the raw values of the `events`, read per sample), keeping T, M and A,
and re-expresses all events on the new transforms. By default the events
are gated first
([`scaling.events`](https://drcytometer.github.io/AutoGating/reference/scaling.events.md)),
because debris, doublets and dead cells spread far below zero and widen
W: the scatter gates, then the viability gate on the dye's own fitted
scale, then every other channel fitted on the viable cells. A message
names the population used. A channel with no negative population in any
sample (under 1\\ events below zero) is left unchanged, with a message
naming it.
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
and
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
convert a model's boundaries to these transforms
([`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)).

With `rule = "robust"`, the spread of the negatives is that of the
population nearest zero
([`robust.reference`](https://drcytometer.github.io/AutoGating/reference/robust.reference.md))
instead of the 5th percentile of all events below zero, so dead cells
and debris among the `events` hardly change it. A channel without
negatives then takes the median reference of the other channels where
that is smaller than its own. With `zero.position`, M is fitted too, so
that zero and the room for the negatives are the same on every fitted
channel: use it to compare experiments or instruments.

## Usage

``` r
auto.transform(
  fcs.setup,
  events = NULL,
  channels = NULL,
  headroom = ag.defaults$auto.w.headroom,
  samples = NULL,
  model = NULL,
  rule = c("percentile", "robust"),
  zero.position = NULL
)
```

## Arguments

- fcs.setup:

  Setup from
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- events:

  Row indices (or logical) of the events W is fitted on, without gating;
  `TRUE` for every event. `NULL` (default) gates `ap$events.per.sample`
  events of each sample down to the viable cells.

- channels:

  Channels to fit (default every logicle channel).

- headroom:

  Passed to
  [`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md).

- samples:

  Samples whose events W is fitted on (default every loaded sample).

- model:

  Gating model whose scatter and viability gates are used instead of
  those made from the panel. Only without `events`.

- rule:

  `"percentile"` (default), the rule of
  [`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md),
  or `"robust"`.

- zero.position:

  Place of zero on the display (0 to 1, for example 0.2), or `NULL`
  (default) to keep M. Needs `rule = "robust"`.

## Value

The setup with `fcs.expr.data` and `ap$transform`, `ap$transform.inv`
and `ap$transform.params` replaced on the fitted channels
([`retransform.channel`](https://drcytometer.github.io/AutoGating/reference/retransform.channel.md)).

## Details

Logicle widths fitted to the data
