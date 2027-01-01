# Time QC

Finds the events acquired while the flow or the signal was disturbed
(see the file header of `qc_time.R` for the method). Run on every event
of one sample, in acquisition order, on the display scale (e.g.
[`read.sample.events`](https://drcytometer.github.io/AutoGating/reference/read.sample.events.md)).
Differences in flow rate that the resolution of the Time channel
explains are ignored. With `ap$time.qc`,
[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
and
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
apply it to every sample before gating.

## Usage

``` r
qc.time(
  data,
  channels,
  time.channel = NULL,
  param = get.autogating.param.minimal()$time.qc.param,
  second.cut = FALSE
)
```

## Arguments

- data:

  Event matrix of one sample, in acquisition order, columns named by
  channel.

- channels:

  Channels whose signal is checked (scatter and fluorescence).

- time.channel:

  Time channel (raw units), or `NULL`: no flow-rate check.

- param:

  Settings: `max.bins`, `min.events.per.bin`, `min.bins` (fewer bins: no
  events removed), `signal` ("quantiles" or "median"), `mad`,
  `min.shift`, `rate.window`, `consecutive.bins`, `flag.removed`
  (fraction removed above which the sample is flagged), `review.shift`
  and `review.events` (shift above which bins that were kept are
  proposed for a second cut, and the smallest fraction of events worth
  proposing); default `ap$time.qc.param` of
  [`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md).

- second.cut:

  Logical. Make the second cut, if one is proposed (see
  [`review.time.qc`](https://drcytometer.github.io/AutoGating/reference/review.time.qc.md)).

## Value

List with

- `keep`:

  Logical, one per event.

- `summary`:

  One-row `data.frame`: n.events, n.removed, fraction.removed, the
  fraction of events in bins flagged by each check (fraction.signal,
  fraction.rate, fraction.consecutive; a bin can be flagged by more than
  one), n.bins, events.per.bin, time.monotonic (Time never decreases;
  `NA` without a Time channel), flag ("time.qc" when more than
  `flag.removed` is removed, else `NA`), message, second.cut ("proposed"
  or "made"; `NA` when the signal does not call for one),
  fraction.proposed (events in the second cut) and proposed.channel (the
  channel that shifts in most of it).

- `bins`:

  `data.frame`, one row per bin: first.event, last.event, shift (largest
  difference of a signal statistic from its median over all bins) and
  shift.channel (its channel), signal, rate, consecutive, removed, flow
  (events per unit time, `NA` where unknown) and proposed (in the second
  cut, made or not).

## Details

Remove disturbances in the flow over time
