# AutoGating App

Opens the app in a browser. Start it empty and choose a folder of FCS
files, or pass an experiment already read with
[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
(and optionally a model). Gates are calculated on the pooled training
events (`ap$events.per.sample` events from each sample marked
`gate.calculation`), as
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
does.

The app has eight pages:

- Data:

  The samples and the panel, read from a folder of FCS files or from CSV
  files, corrected in the page and loaded.

- Transforms:

  The logicle, log or linear transform of each channel, previewed on the
  training events or any population; stored boundaries follow the
  change.

- Setup:

  Four ways to make the gates. *Auto* lists the populations of the cell
  type database that the panel can gate
  ([`gateable.populations`](https://drcytometer.github.io/AutoGating/reference/gateable.populations.md))
  and builds those chosen, with populations of your own, into gates
  ([`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)).
  *Draw* takes polygons, rectangles and quadrants drawn on any
  population
  ([`drawn.gates`](https://drcytometer.github.io/AutoGating/reference/drawn.gates.md)).
  *Convert* imports the gates of a FlowJo workspace. *Load* opens an
  `.agmodel` file and matches its channels to the panel. Drawn and
  imported gates get a proposed calculated gate each
  ([`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md)),
  to take or leave.

- Hierarchy:

  The gates with each population's share of its parent, the figure of
  the selected gate and its editor. Clicking the figure sets a threshold
  by hand.

- Train:

  The training samples, the calculation of every gate and the test of
  how far each gate depends on the donors.

- Run:

  Gates every sample
  ([`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md))
  in a separate R process that goes on when the app is closed, from a
  script that also runs without the app.

- Results:

  Population shares, flagged gates and sample QC of a run, and the
  comparison of groups of samples
  ([`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)).

- Export:

  Saves the model
  ([`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)),
  the transforms and the training figures, and returns the model to R.

Changes to the gates can be undone. Opened without an experiment, the
app keeps its state in `autogating_app_state.rds` in `dir` and takes it
up when it is opened there again.

## Usage

``` r
autogating.app(
  fcs.setup = NULL,
  ap = NULL,
  model = NULL,
  launch.browser = interactive(),
  dir = getwd(),
  port = NULL
)
```

## Arguments

- fcs.setup:

  Optional experiment returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Optional autogating parameter object: with `fcs.setup` it sets the
  training events, figure and output settings; without, it fills the
  files of the Data page.

- model:

  Optional gating model; without one, the files named in `ap` are used
  (as in
  [`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)),
  else the model starts empty.

- launch.browser:

  Passed to [`runApp`](https://rdrr.io/pkg/shiny/man/runApp.html).

- dir:

  Folder the app starts in, for browsing, saving and new runs.

- port:

  Optional port, passed to
  [`runApp`](https://rdrr.io/pkg/shiny/man/runApp.html).

## Value

When closed with "Return to R", a list with the `model` and the
`fcs.setup` (whose transforms may have changed); otherwise `NULL`.

## Details

Open the AutoGating app
