# Run Gating on Every Sample

Applies the model returned by
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
(or read with
[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md))
to each sample on its own, every event of it read from its FCS file
([`read.sample.events`](https://drcytometer.github.io/AutoGating/reference/read.sample.events.md)),
as Honeychrome Automated Gating does: each gate uses its application
mode from `model$application` ("fixed" applies the stored boundary,
"recalculate" calculates it on the sample and flags a move larger than
the drift limit). Stored boundaries are first converted to the data's
axis transforms
([`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md)).
With `ap$worker.n > 1`, samples are gated in parallel through
[`create.parallel.lapply`](https://rdrr.io/pkg/AutoSpectral/man/create.parallel.lapply.html).

With a list of models named by batch
([`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)),
each sample is gated with the model of its batch.

Controls (`control` column of the experiment file) are not in the
tables; the gates are checked with them
([`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md)).
The combinations of markers chosen with
[`add.combinations`](https://drcytometer.github.io/AutoGating/reference/add.combinations.md)
are counted in every sample.

With `ap$time.qc`, the events acquired while the flow was disturbed are
removed from each sample first
([`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md)),
so the root count and every frequency are of the events kept.

With `ap$figure.samples`, each gate is drawn on each sample in
`ap$figure.dir/<sample>`
([`write.gate.figures`](https://drcytometer.github.io/AutoGating/reference/write.gate.figures.md)).

Three CSV files are written to `ap$statistics.dir`:

- `ap$population.statistics.filename`:

  One row per sample and population (see
  [`population.table`](https://drcytometer.github.io/AutoGating/reference/population.table.md)),
  with a `sample` column.

- `ap$median.statistics.filename`:

  Median of each lineage and activation channel in each population:
  `median` on the display scale and `median.raw` in raw units.

- `ap$status.filename`:

  Per sample and gate: source of the boundary, drift, flag and message.

With `ap$time.qc`, the time QC summary of each sample is written to
`ap$time.qc.filename` as well, the check of the controls to
`ap$control.filename` and the marker combinations to
`ap$combination.filename`.

With `ap$display.events` above 0, that many events of each sample are
kept in `ap$statistics.dir/display_events`, so that populations can be
drawn after the run
([`population.figure`](https://drcytometer.github.io/AutoGating/reference/population.figure.md)).

## Usage

``` r
run.autogating(fcs.setup, model, ap, keep.results = FALSE)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- model:

  Gating model with trained boundaries, or a list of them named by
  batch.

- ap:

  Autogating parameter object returned by
  [`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md).

- keep.results:

  Return the gating result of each sample, with the events of every
  population. Default `FALSE`: these grow with the number of events and
  are not needed for the statistics.

## Value

A named list:

- `results`:

  With `keep.results`, the gating result of each sample (see
  [`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md));
  row indices refer to the rows of
  `read.sample.events(fcs.setup, sample)` kept by time QC. Otherwise
  `NULL`.

- `time.qc`:

  With `ap$time.qc`, the time QC summary of each sample
  ([`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md));
  otherwise `NULL`.

- `population.table`, `medians`, `status`:

  The tables written to disk.

- `model`:

  The model as applied (boundaries in the data's transforms); with one
  per batch, that of the first batch.

- `models`, `batch`:

  With one model per batch, the models as applied and the batch of each
  sample; otherwise `NULL`.

- `controls`:

  Result of
  [`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md),
  or `NULL` without controls.

- `combinations`:

  Counts of the marker combinations
  ([`combination.table`](https://drcytometer.github.io/AutoGating/reference/combination.table.md)),
  or `NULL` when none were chosen.

- `display`:

  Where the display events are and how they are drawn: dir, files (named
  by sample), axes and param; `NULL` when none are kept.

## Details

Apply a gating model to every sample

## See also

[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md),
[`read.sample.events`](https://drcytometer.github.io/AutoGating/reference/read.sample.events.md),
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md),
[`population.table`](https://drcytometer.github.io/AutoGating/reference/population.table.md),
[`population.medians`](https://drcytometer.github.io/AutoGating/reference/population.medians.md)
