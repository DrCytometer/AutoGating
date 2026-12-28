# Auto-Transform

Sets the logicle width W of every logicle channel of a setup from its
own events
([`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md)
on the raw values of the `events`, read per sample), keeping T, M and A,
and re-expresses all events on the new transforms. Pass the events of a
cells or singlets population: off-scale and debris events spread far
below zero and widen W (Honeychrome fits W on its Singlets or Cells
population). A channel with no negative population in any sample (under
1\\ events below zero) is left unchanged, with a message naming it.
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
and
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
convert a model's boundaries to these transforms
([`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)).

## Usage

``` r
auto.transform(
  fcs.setup,
  events = NULL,
  channels = NULL,
  headroom = ag.defaults$auto.w.headroom,
  samples = NULL
)
```

## Arguments

- fcs.setup:

  Setup from
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- events:

  Row indices (or logical) of the events W is fitted on; `NULL`
  (default) uses every event.

- channels:

  Channels to fit (default every logicle channel).

- headroom:

  Passed to
  [`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md).

- samples:

  Samples whose events W is fitted on (default every loaded sample).

## Value

The setup with `fcs.expr.data` and `ap$transform`, `ap$transform.inv`
and `ap$transform.params` replaced on the fitted channels
([`retransform.channel`](https://drcytometer.github.io/AutoGating/reference/retransform.channel.md)).

## Details

Logicle widths fitted to the data
