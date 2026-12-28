# Write Gate Figures

One PNG per applied gate
([`gate.figure`](https://drcytometer.github.io/AutoGating/reference/gate.figure.md)),
named by gate number and gate name, written with ragg; gates with
`figure = FALSE` are skipped.

## Usage

``` r
write.gate.figures(
  gate.defs,
  result,
  data,
  fcs.setup,
  ap,
  dir,
  title = NULL,
  seed = ap$seed %||% 0L
)
```

## Arguments

- gate.defs:

  List of gate definitions.

- result:

  Gating result
  ([`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md)).

- data:

  Event matrix the result refers to.

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
  (panel types, transforms and axis titles).

- ap:

  Autogating parameter object (`figure.*`).

- dir:

  Output directory (created when missing).

- title:

  Optional text put before each gate name.

- seed:

  Seed of the event subsamples.

## Value

Character vector of the files written, invisibly.

## Details

Write a figure of every gate
