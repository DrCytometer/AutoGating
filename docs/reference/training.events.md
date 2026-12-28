# Training Events

Draws at most `events.per.sample` events from each training sample (all
of a smaller sample), so that every sample weighs the same in the pooled
data. The caller's random stream is restored afterwards.

## Usage

``` r
training.events(fcs.setup, samples, events.per.sample, seed)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- samples:

  Training sample names.

- events.per.sample:

  Events per sample; 0 keeps all.

- seed:

  Seed of the subsample.

## Value

List with `rows` (row indices of `fcs.setup$fcs.expr.data`) and
`per.sample` (per sample: `n_events_used`, `n_events_file`, the events
in the FCS file when `fcs.setup$fcs.sample.event.n` records them, and
`n_events_kept`, those left after time QC).

## Details

Pooled training events
