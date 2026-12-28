# Gate Figure

Collects what is drawn of a gate on its parent population's events as
applied in a gating result; see the file header of `gate_figures.R`. At
most `ap$figure.max.events` events are drawn (a seeded subsample, the
caller's random number stream is left as it was). Printing the figure
draws it on the current device.

## Usage

``` r
gate.figure(gate.def, result, data, axes, ap, title = NULL, seed = 0L)
```

## Arguments

- gate.def:

  Gate definition (a replicate gate is drawn with its origin's channels;
  see
  [`effective.gate.def`](https://drcytometer.github.io/AutoGating/reference/effective.gate.def.md)).

- result:

  Gating result
  ([`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md)).

- data:

  Event matrix the result refers to.

- axes:

  Figure axes
  ([`figure.axes`](https://drcytometer.github.io/AutoGating/reference/figure.axes.md)).

- ap:

  Autogating parameter object (`figure.*`, `density.grid.n`,
  `bandwidth.factor`).

- title:

  Optional text put before the gate name (e.g. the sample).

- seed:

  Seed of the subsample.

## Value

An `ag.gate.figure` object (drawn by its `print` method), or `NULL` when
the gate was not applied or a channel has no axis.

## Details

Figure of one gate
