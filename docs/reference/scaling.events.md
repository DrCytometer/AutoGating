# Scaling Events

Gates the training events down to the viable cells, so that debris,
doublets and dead cells, which spread far below zero, do not set the
scales. The scatter gates come first. The viability dye is then scaled
on the cells they leave (`fit`), and the viability gate is calculated on
that scale.

## Usage

``` r
scaling.events(
  fcs.setup,
  rows,
  model = NULL,
  fit = function(fcs.setup, rows, channels) fcs.setup
)
```

## Arguments

- fcs.setup:

  Setup from
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- rows:

  Row indices of the events to gate.

- model:

  Optional gating model. Its gates down to its anchor population
  ([`anchor.population`](https://drcytometer.github.io/AutoGating/reference/anchor.population.md))
  are used, with their stored boundaries where it has them; without a
  model, or one without an anchor population,
  [`clean.up.gates`](https://drcytometer.github.io/AutoGating/reference/clean.up.gates.md).

- fit:

  Function of a setup, row indices and channels that returns the setup
  with those channels scaled on those events.

## Value

List with `fcs.setup` (the viability dye rescaled), `rows` (the events
inside), `fitted` (channels scaled already) and `population` (its name,
or `NULL` when the events could not be gated and `rows` are all of
them).

## Details

Events that the display scales are fitted on
