# Training Set

The samples marked `gate.calculation` in the experiment file (every
sample that is not a control when none is marked) and
`ap$events.per.sample` events drawn from each
([`training.events`](https://drcytometer.github.io/AutoGating/reference/training.events.md),
seed `ap$seed`): the events
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
trains on. Pass `data` to
[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md)
to convert imported gates on the same events.

## Usage

``` r
training.set(fcs.setup, ap)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object.

## Value

List with samples, events.per.sample, seed, rows, per.sample, donor (of
each pooled event), data (the pooled events) and messages.

## Details

Training samples and events of an experiment
