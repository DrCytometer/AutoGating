# AutoGating

Automated, reproducible gating of flow cytometry data in R, compatible with the
Automated Gating plugins of Honeychrome.

A gate hierarchy (singlets, cells, thresholds on one or two channels, polygons,
gates copied from other gates) is trained on pooled events from a set of training
samples and applied to every sample. Thresholds are calculated from the data: a
Gaussian mixture crossover, a symmetric tail, a density valley or Otsu's method,
or copied from another gate or a reference population. Models are read and
written as Honeychrome `.agmodel` files, so a model built in R opens in
Honeychrome and the other way round. FlowJo workspaces can be imported and their
drawn gates converted to calculated ones.

## Installation

```r
install.packages("pak")
pak::pak("DrCytometer/AutoGating")

# for the app
pak::pak(c("shiny", "DT", "shinyFiles", "shinyjs", "callr", "ps"))

# for counts tested with edgeR, and for predicting groups and age
pak::pak(c("edgeR", "glmnet", "ranger"))
```

## Pipeline

The FCS files are compensated or unmixed data: unmix spectral data first
(AutoSpectral, Honeychrome or the instrument software). Compensation of
conventional data can be done here with `compensation.filename`.

```r
library(AutoGating)

ap <- get.autogating.param(
    cytometer           = "aurora",            # or "symphony", "fortessa", "id7000"
    data.dir            = "fcs",
    panel.filename      = "panel.csv",         # dye, antigen, type
    experiment.filename = "experiment.csv",    # filename, sample, gate.calculation, donor
    model.filename      = "model.agmodel",     # or population.gates.filename for R gate lists
    statistics.dir      = "statistics",
    figure.dir          = "figures"
)

fcs.setup <- setup.autogating(ap)           # read, compensate, transform
model     <- define.gates(fcs.setup, ap)    # train gates without a stored boundary
write.agmodel(model, "model.agmodel", fcs.setup$fcs.panel)
gating    <- run.autogating(fcs.setup, model, ap)   # counts, medians, gate status

stats <- differential.statistics(gating, "samples.csv", group.column = "group",
                                 output.dir = "differential")
```

`create.panel.file()` and `create.experiment.file()` draft the panel and
experiment files from the FCS files; check the draft panel and remove the
channels that are not gated (for example an event ID or autofluorescence
channel). Figures of every gate on the training events are written by
`define.gates()` (`figure.training = FALSE` skips them); `figure.samples = TRUE`
draws every gate on every sample as well.

## From a FlowJo workspace

```r
fcs.setup <- import.transform(fcs.setup, "template.wspt")   # the workspace's display scales
imported  <- import.flowjo.workspace("template.wspt", fcs.setup, ap)
imported$mapping                                    # FlowJo parameter -> panel channel
converted <- convert.imported.gates(imported$gate.definitions,
                                    training.set(fcs.setup, ap)$data,   # the events define.gates trains on
                                    transforms = fcs.setup$ap$transform.params,
                                    panel      = fcs.setup$fcs.panel)
converted$proposals                                 # algorithm chosen for each gate, with its agreement
model <- define.gates(fcs.setup, ap, model = new.agmodel(converted$gate.definitions))
```

Drawn gates are first applied as drawn; `convert.imported.gates()` replaces each
with the calculated gate (type and threshold algorithm) that best reproduces it
on the data. Gates with a low `agreement` are worth checking in the figures or
the app.

## From population names

```r
markers <- fcs.setup$fcs.marker
panel   <- fcs.setup$fcs.panel
gateable.populations(markers, panel)                # what this panel can gate
plan  <- plan.populations(c("CD4 Treg", "CD8 Tconv EM", "Plasmablast"), markers, panel)
# or the names in a hierarchy, as given or read from a FlowJo workspace:
plan  <- plan.hierarchy(c("Cells", "Cells > CD3+", "Cells > CD3+ > CD8+"), markers, panel)
plan  <- plan.flowjo.hierarchy("template.wspt", markers, panel)
model <- build.gating.model(plan, markers, panel)
model <- define.gates(fcs.setup, ap, model)
```

The plan is a data frame with one row per population and can be edited before
the model is built: `gate_markers` says what defines the population within its
parent (`"CD45RA-;CCR7+"`), and `note` why a population could not be gated.
Definitions come from the cell type database that Honeychrome also uses.

## App

```r
result <- autogating.app()                          # load an experiment in the app
result <- autogating.app(fcs.setup, ap, model)      # or edit one read in R
model  <- result$model
```

- **Data**: choose a folder of FCS files; the samples and the panel are filled in
  from the files and can be corrected, or are read from CSV files.
- **Transforms**: take the display scales of a FlowJo workspace or a SpectroFlo
  experiment, or change the logicle, log or linear transform of each channel,
  previewed on any population.
- **Setup**: make the gates in one of four ways.
  - *Auto*: choose the species, the tissues (and whole blood), gate every population the panel allows, from the
    cell type database, and add your own.
  - *Draw*: draw polygons, rectangles and quadrants on the events.
  - *Convert*: load a FlowJo workspace.
  - *Load*: open an `.agmodel` file.

  Drawn and imported gates get a proposed calculated gate, shown beside the
  original with a score of their agreement; convert it or keep the gate as drawn.
- **Hierarchy**: every gate with its figure and an editor for its parent, channels,
  populations, algorithm and settings. Click the figure to set a threshold by hand.
- **Train**: calculate every gate, test how far each depends on the donors, and
  see all figures together.
- **Run**: gate every sample in a separate R process, which goes on when the app is
  closed. Each run folder has a script that repeats the run without the app.
- **Results**: population shares, flagged gates, sample QC, figures per sample, and
  tests of frequencies, counts and marker medians between groups or along a number
  such as age. Click a row or a point to open the population.
- **Populations**: where a population is gated in each group, its frequency in every
  sample as violin plots or along the number, and its markers.
- **Explore**: a map of the samples, how well the populations predict the group, and
  an age predicted from the populations.
- **Enrichment**: which immune states, such as CD8 T-cell exhaustion, differ between
  the groups or follow a number, from a library for human or mouse, and whether the
  features of a state rise and fall together.
- **Export**: save the model, the transforms, the figures and a report of the
  results, and return to R.

Changes to the gates can be undone, and the app takes up where you left it when it
is opened in the same folder. It needs the packages shiny, DT, shinyFiles, shinyjs,
callr and ps; some tests on the Results and Explore pages need edgeR, glmnet and ranger.

## Funding

This work has received funding from the KU Leuven C1 program, the European Union’s
Horizon 2020 research and innovation programme under grant agreement No 874707
(EXIMIOUS), Wellcome Investigator Award, 222442/A/21/Z and UKRI Proactive
Vaccinology Award, MR/Y004450/1 (IMMPROVE).
