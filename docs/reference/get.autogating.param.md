# Build Autogating Parameter List

Public entry point for the autogating parameter system. Calls
[`get.autogating.param.minimal()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.minimal.md)
to establish universal defaults, then dispatches to the
instrument-specific override function (e.g.
[`get.autogating.param.symphony()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.symphony.md))
identified by the `cytometer` argument, and returns the completed list.

## Usage

``` r
get.autogating.param(
  cytometer,
  data.dir,
  panel.filename,
  experiment.filename,
  compensation.filename = NULL,
  transformation.filename = NULL,
  population.gates.filename = NULL,
  activation.gates.filename = NULL,
  model.filename = NULL,
  events.per.sample = 50000L,
  stability.splits = 10L,
  borrow.below = 1000L,
  stacked.separator = "_",
  figure.dir = "figures",
  figure.training = TRUE,
  figure.samples = FALSE,
  display.events = 20000L,
  statistics.dir = "statistics",
  population.statistics.filename = "population_statistics.csv",
  median.statistics.filename = "population_medians.csv",
  status.filename = "gating_status.csv",
  time.qc = FALSE,
  time.qc.filename = "time_qc.csv",
  time.qc.second.cut = character(0),
  sample.qc.filename = "sample_qc.csv",
  control.filename = "control_check.csv",
  combination.filename = "marker_combinations.csv",
  seed = 20180101L,
  worker.n = 1L
)
```

## Arguments

- cytometer:

  Character string identifying the cytometer (e.g. `"symphony"`,
  `"aurora"`, `"id7000"`). Must match a loaded
  `get.autogating.param.<cytometer>()` function (matched
  case-insensitively via
  [`get0()`](https://rdrr.io/r/base/exists.html)).

- data.dir:

  Character. Path to the directory containing FCS files.

- panel.filename:

  Character. Path to the panel CSV file with columns `dye`, `antigen`,
  and `type`.

- experiment.filename:

  Character. Path to the experiment CSV file with columns `filename`,
  `sample`, and `gate.calculation`, and optionally `donor` and `batch`.

- compensation.filename:

  Character or `NULL`. Path to a square compensation matrix CSV. `NULL`
  disables spectral compensation.

- transformation.filename:

  Character or `NULL`. Path to a per-experiment transformation override
  CSV keyed by `dye`, with either Gating-ML columns (`id`, `scale.t`,
  `linear.a`, `logicle.w`, `logicle.m`, `logicle.a`, `log.m`) or FlowJo
  biex columns (`max.range`, `pos`, `neg`, `width`); see
  [`read.transformation`](https://drcytometer.github.io/AutoGating/reference/read.transformation.md).
  A FlowJo workspace (`.wsp`, `.wspt`) or a SpectroFlo experiment or
  worksheet (`.Expt`, `.WTML`) can take its place, whose display scales
  are then used
  ([`read.display.scales`](https://drcytometer.github.io/AutoGating/reference/read.display.scales.md)).
  `NULL` uses the cytometer defaults in `ap$transform.defaults`.

- population.gates.filename:

  Character or `NULL`. Path to an R source file or RDS file containing
  the population gate definition list. `NULL` uses an empty list (no
  population gating).

- activation.gates.filename:

  Character or `NULL`. Path to an R source file or RDS file containing
  the activation gate definition list. `NULL` uses an empty list (no
  activation gating).

- model.filename:

  Character or `NULL`. Path to a gating model (`.agmodel`, e.g. saved by
  Honeychrome). When set, it is used instead of the gate definition
  files; see
  [`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md).

- events.per.sample:

  Integer. Events drawn from each training sample for gate calculation
  (0 = all). Default `50000L`, as in Honeychrome.

- stability.splits:

  Integer. Number of times the training donors are split into halves to
  test whether each gate depends on them
  ([`gate.stability`](https://drcytometer.github.io/AutoGating/reference/gate.stability.md));
  0 skips the test. Default `10L`.

- borrow.below:

  Integer. Tail thresholds of a population with fewer pooled training
  events than this are calculated on the nearest population above it
  with at least 10,000
  ([`borrow.thresholds`](https://drcytometer.github.io/AutoGating/reference/borrow.thresholds.md));
  0 always uses the population itself. Default `1000L`.

- stacked.separator:

  Character. The sign written between the markers of a channel that
  carries several, in the `antigen` column of the panel: `"_"` (default)
  for CD4_IgM, `"/"` for CD4/IgM. See
  [`stacked.markers`](https://drcytometer.github.io/AutoGating/reference/stacked.markers.md).

- figure.dir:

  Character. Directory of the gate figures. Default `"figures"`.

- figure.training:

  Logical. Draw each gate on the pooled training events in
  [`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
  (`figure.dir/training`). Default `TRUE`.

- figure.samples:

  Logical. Draw each gate on each sample in
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
  (`figure.dir/<sample>`); one PNG per gate and sample. Default `FALSE`.

- display.events:

  Integer. Events of each sample kept by
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
  for drawing populations after the run
  ([`population.figure`](https://drcytometer.github.io/AutoGating/reference/population.figure.md));
  0 keeps none. Default `20000`.

- statistics.dir:

  Character. Directory where output CSV statistics are written. Default
  `"statistics"`.

- population.statistics.filename:

  Character. Filename (within `statistics.dir`) for population
  statistics output. Default `"population_statistics.csv"`.

- median.statistics.filename:

  Character. Filename (within `statistics.dir`) for the median of each
  channel in each population. Default `"population_medians.csv"`.

- status.filename:

  Character. Filename (within `statistics.dir`) for the per-sample,
  per-gate gating status. Default `"gating_status.csv"`.

- time.qc:

  Logical. Remove the events acquired while the flow was disturbed from
  every sample before gating
  ([`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md),
  with the settings in `ap$time.qc.param`); downstream frequencies are
  then of the events kept. Default `FALSE`.

- time.qc.filename:

  Character. Filename (within `statistics.dir`) for the time QC of each
  sample, written by
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
  when `time.qc` is on. Default `"time_qc.csv"`.

- time.qc.second.cut:

  Character. Samples whose second cut you approved (see
  [`review.time.qc`](https://drcytometer.github.io/AutoGating/reference/review.time.qc.md)).
  Default none.

- sample.qc.filename:

  Character. Filename (within `statistics.dir`) for the QC of each
  sample written by
  [`sample.qc`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md).
  Default `"sample_qc.csv"`.

- control.filename:

  Character. Filename (within `statistics.dir`) of the check of the
  gates with the control files
  ([`check.controls`](https://drcytometer.github.io/AutoGating/reference/check.controls.md)).
  Default `"control_check.csv"`.

- combination.filename:

  Character. Filename (within `statistics.dir`) of the counts of the
  marker combinations
  ([`add.combinations`](https://drcytometer.github.io/AutoGating/reference/add.combinations.md)).
  Default `"marker_combinations.csv"`.

- seed:

  Integer. Random seed of the training subsample. Default `20180101L`.

- worker.n:

  Integer. Number of samples gated in parallel (via
  [`AutoSpectral::create.parallel.lapply`](https://rdrr.io/pkg/AutoSpectral/man/create.parallel.lapply.html));
  1 gates them one after another. Default `1L`.

## Value

A named list (the *autogating parameter object*, `ap`) containing all
pipeline configuration: file paths, the singlet scatter pair,
transformation defaults, figure settings and output file names.

## Details

Build the complete autogating parameter list for a given cytometer

## See also

[`get.autogating.param.symphony`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.symphony.md),
[`get.autogating.param.aurora`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.aurora.md),
[`get.autogating.param.id7000`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.id7000.md),
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
