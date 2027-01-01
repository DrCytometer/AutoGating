# Set Up FCS Data for Autogating

Orchestrates the input stage of the AutoGating pipeline:

1.  Reads and validates the experiment manifest CSV.

2.  Reads and validates the panel CSV; drops the `AutoF`
    autofluorescence channel if present.

3.  Builds the Gating-ML transforms for every panel channel via
    [`read.transformation`](https://drcytometer.github.io/AutoGating/reference/read.transformation.md)
    (logicle for fluorescence, linear for scatter, identity for time).

4.  Reads each training sample with
    [`read.sample.events`](https://drcytometer.github.io/AutoGating/reference/read.sample.events.md),
    removes disturbances in the flow with
    [`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md)
    when `ap$time.qc` is on, and keeps at most `ap$events.per.sample` of
    its events (all of a smaller sample; seed `ap$seed`). The training
    samples are those marked `gate.calculation` in the manifest, or
    every sample when none is marked. Controls are never training
    samples.

5.  Stacks these events into one matrix, with a factor giving each
    event's sample.

Only the training events are held in memory.
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
reads every sample in full, one at a time, when it gates it.

A sample with an entry in the optional `control` column of the manifest
is a control: a sample stained without one antibody (fluorescence minus
one, FMO), or not stimulated. The entry names the markers it is negative
for, separated by ";", such as `CD39` or `IFNg;IL-2;TNF`. Controls are
left out of the training and the results, and the gates are checked with
them
([`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md)).
To compare unstimulated with stimulated samples, leave the column empty
and give them a group instead.

Compensation follows the FCS `$SPILLOVER` convention: the CSV holds the
spillover matrix (rows = fluorochromes, columns = detectors, diagonal
1), and the compensated values are \\(X S^{-1}\\) on the lineage and
activation channels.

The function returns a named list (`fcs.setup`) that bundles the
expression matrix with all derived metadata vectors and panel indices
required by
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
and
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).
Transforms are also written back into `ap` (via the `ap` argument,
passed by reference using `<<-` would be inappropriate; instead the
caller should update `ap` from `fcs.setup$ap`).

## Usage

``` r
setup.autogating(ap)
```

## Arguments

- ap:

  Autogating parameter object returned by
  [`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md).
  Must contain valid values for `ap$experiment.filename`,
  `ap$panel.filename`, `ap$data.dir`, `ap$compensation.filename` and
  `ap$transformation.filename`.

## Value

A named list with the following elements:

- `fcs.expr.data`:

  Numeric matrix, training events x all markers, on the display scale,
  without row names. Column order matches `fcs.marker` (scatter, time,
  lineage, activation). Events are in sample order, then file order.

- `fcs.sample`:

  Character vector of unique sample identifiers (one per FCS file), in
  manifest order.

- `fcs.sample.n`:

  Integer. Total number of samples.

- `fcs.sample.filename`:

  Character vector of FCS filenames (relative to `ap$data.dir`), in
  manifest order.

- `fcs.sample.gate.calc`:

  Character vector of sample names for which `gate.calculation == TRUE`
  in the manifest.

- `fcs.sample.control`:

  List named by control, the channels of the markers each is negative
  for; empty without controls.

- `fcs.sample.donor`, `fcs.sample.batch`:

  Character vectors named by sample, from the optional `donor` and
  `batch` columns of the manifest. A sample without a donor is its own
  donor; `fcs.sample.batch` is `NULL` without a `batch` column.

- `fcs.event.n`:

  Integer. Number of events in `fcs.expr.data`.

- `fcs.event.sample`:

  Factor. Per-event sample membership (one entry per row of
  `fcs.expr.data`), levels in manifest order (every sample).

- `fcs.sample.event.n`:

  Integer vector named by sample. Events in the FCS file of each
  training sample; `NA` for the samples not read.

- `fcs.panel`:

  data.frame. Validated panel table (columns `dye`, `antigen`, `type`)
  with `type` as a factor and `AutoF` rows removed.

- `fcs.panel.scatter.idx`:

  Integer vector. Row indices of scatter channels in `fcs.panel`.

- `fcs.panel.lineage.idx`:

  Integer vector. Row indices of lineage channels.

- `fcs.panel.activation.idx`:

  Integer vector. Row indices of activation channels.

- `fcs.panel.time.idx`:

  Integer vector. Row indices of the time channel (raw values, not
  rescaled).

- `fcs.marker`:

  Character vector. All antigen names in pipeline column order (scatter,
  time, lineage, activation).

- `fcs.channel.map`:

  Named character vector, channel to the markers it carries, those of a
  channel with several joined by "\_" whichever `ap$stacked.separator`
  the panel uses
  ([`stacked.markers`](https://drcytometer.github.io/AutoGating/reference/stacked.markers.md)).
  Give it to
  [`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md),
  [`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
  and the other functions that work from marker names.

- `fcs.marker.scatter`:

  Character vector. Scatter antigen names.

- `fcs.marker.lineage`:

  Character vector. Lineage antigen names.

- `fcs.marker.activation`:

  Character vector. Activation antigen names.

- `fcs.marker.label.figure`:

  Named character vector. Display labels for axis titles (format:
  `"<dye> - <antigen>"` for fluorescence channels), named by antigen.

- `fcs.marker.label.table`:

  Named character vector. Antigen names as column labels for statistics
  tables, named by antigen.

- `fcs.compensation`:

  Spillover matrix applied to the events
  ([`read.compensation.csv`](https://drcytometer.github.io/AutoGating/reference/read.compensation.csv.md)),
  or `NULL`.

- `fcs.time.qc`:

  With `ap$time.qc`, the time QC summary of each training sample
  ([`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md),
  with a `sample` column); otherwise `NULL`.

- `ap`:

  The input `ap` list, augmented with `ap$transform` and
  `ap$transform.inv` (forward and inverse transform functions keyed by
  antigen name) and `ap$transform.params` (the transform parameters,
  keyed by antigen).

## Details

Read, compensate, and transform FCS data for an experiment

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md),
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md),
[`read.sample.events`](https://drcytometer.github.io/AutoGating/reference/read.sample.events.md),
[`read.transformation`](https://drcytometer.github.io/AutoGating/reference/read.transformation.md),
[`read.compensation.csv`](https://drcytometer.github.io/AutoGating/reference/read.compensation.csv.md)
