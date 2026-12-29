# Automated gating with AutoGating

This vignette walks through the ST1 example: 25 human samples stained
with a 31-channel T cell panel on a BD instrument, gated with the ST1
gate hierarchy (52 population gates and 363 activation gates). The ST1
inputs are in `scripts/ST1` of the source repository; the FCS files are
not distributed with the package, so the code is not run here.

## The idea

Manual gating draws the same gates on every sample by eye. AutoGating
describes each gate by *how* it should be placed rather than *where*:
“the threshold on CD4 where the negative and positive populations
cross”, “the band of events where FSC-H follows FSC-A”. The gates are
first calculated on pooled events from a set of training samples, giving
a model; the model is then applied to every sample, either at the
trained positions (“fixed”) or calculated again on each sample
(“recalculate”) with a warning when a gate moves further than expected.

Models are Honeychrome `.agmodel` files, so a model built in R opens in
Honeychrome’s Automated Gating plugin, and a model built in Honeychrome
runs here.

## Inputs

Three files describe an experiment.

The **panel** (`fcs_panel_st1.csv`) lists each channel to read: its FCS
name (`dye`), the name used for gating (`antigen`) and its `type`:

- `scatter`: forward and side scatter, shown on linear axes;
- `time`;
- `lineage` and `activation`: fluorescence channels, shown on logicle
  axes. Medians are reported for both.

[`create.panel.file()`](https://drcytometer.github.io/AutoGating/reference/create.panel.file.md)
drafts a panel from an FCS file.

The **experiment file** (`fcs_experiment_st1.csv`) lists the FCS files,
a sample name for each, and `gate.calculation`: `TRUE` for the samples
whose events are pooled to train the gates. An optional `donor` column
names the donor of each sample:
[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
then also trains the gates on halves of the donors and reports those
that depend on which donors were used
([`gate.stability()`](https://drcytometer.github.io/AutoGating/reference/gate.stability.md)).
[`create.experiment.file()`](https://drcytometer.github.io/AutoGating/reference/create.experiment.file.md)
drafts the file from a metadata table and a folder of FCS files.

The **parameters**
([`get.autogating.param()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md))
name these files and the cytometer, whose defaults set the display
transforms and figure ranges. Optional files add a compensation
(spillover) matrix for conventional data and per-channel transforms
(`transformation.filename`, Gating-ML or FlowJo biex columns, keyed by
dye).

\
[`library`](https://rdrr.io/r/base/library.html)`(`` `[`AutoGating`](https://drcytometer.github.io/AutoGating/)` ``)`\
\
`st1.dir`` ``<-`` ``"scripts/ST1"`\
`ap`` ``<-`` `[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)`(`\
`    cytometer                 ``=`` ``"symphony"``,`\
`    data.dir                  ``=`` ``"path/to/st1_fcs"``,`\
`    panel.filename            ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`` ``st1.dir``, ``"fcs_panel_st1.csv"`` ``)``,`\
`    experiment.filename       ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`` ``st1.dir``, ``"fcs_experiment_st1.csv"`` ``)``,`\
`    compensation.filename     ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`` ``st1.dir``, ``"fcs_compensation_st1.csv"`` ``)``,`\
`    transformation.filename   ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`` ``st1.dir``, ``"fcs_transformation_st1.csv"`` ``)``,`\
`    population.gates.filename ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`` ``st1.dir``, ``"fcs_population_gates_st1.r"`` ``)``,`\
`    activation.gates.filename ``=`` `[`file.path`](https://rdrr.io/r/base/file.path.html)`(`` ``st1.dir``, ``"fcs_activation_gates_st1.r"`` ``)``,`\
`    statistics.dir            ``=`` ``"st1_output/statistics"``,`\
`    figure.dir                ``=`` ``"st1_output/figures"``,`\
`    worker.n                  ``=`` ``4L`\
`)`

## Reading the data

[`setup.autogating()`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
reads each FCS file
([`AutoSpectral::readFCS`](https://rdrr.io/pkg/AutoSpectral/man/readFCS.html)),
keeps the panel channels, applies the compensation, and puts every
channel on the display scale used for gating: 0 to 1, with 1 the top of
the instrument range. Fluorescence channels use the logicle transform
(linear around zero, log for bright events), scatter channels a linear
one. Thresholds and polygons are stored on this scale, the same scale
Honeychrome and FlowKit use.

Only the training samples are read here, and at most `events.per.sample`
events of each are kept: the events the gates are trained on. Every
other sample is read in full when
[`run.autogating()`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
gates it, one sample at a time, so memory does not grow with the size of
the cohort.

\
`fcs.setup`` ``<-`` `[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)`(`` ``ap`` ``)`

## Gates

Each gate has a type, a parent population and an algorithm:

- **singlets**: a band around the line of FSC-H against FSC-A; doublets
  fall below it. The band is 3 robust standard deviations wide
  (`width.sd`). “singlets_mixture” instead spans the populations on the
  height-to-area ratio (neutrophils and lymphocytes sit at different
  ratios); it needs debris removed above it.
- **free**: “cells” draws a rectangle on FSC and SSC from the debris cut
  up to where the cells’ density fades; “not_debris” keeps everything
  above a curve that cuts off the debris corner, so cells low on FSC but
  higher on SSC stay in; “all” is the outline of every event.
- **1dsep**: one threshold on one channel, giving the populations below
  and above it. It can be shown against a second channel.
- **2dsep**: a threshold on each of two channels, giving four quadrants;
  quadrants can be joined into one population (three quadrants make an
  L).
- **replicate**: the same gate as another one, applied to a different
  parent.

Thresholds come from the data of the parent population:

- **mixture**: fits two bell curves (negative and positive) and puts the
  threshold where they cross. Best when both populations are present.
- **tail**: puts the threshold just above the negative population, so
  that only a set small fraction (0.0001) of a symmetric negative would
  be called positive. Best for a rare or dim positive population.
- **robust_tail**: the same, but the width of the negative population
  comes from all of its lower side instead of its few lowest events, so
  outliers hardly move it.
- **positive_tail**: robust_tail turned round, for a marker that nearly
  all cells carry: the lower edge of the positive population.
- **blend**: between robust_tail and mixture, nearer to the mixture the
  better the two populations separate. The starting choice for a new
  gate.
- **kde_min**: the lowest point of the density between the two peaks.
- **otsu**: the cut that best separates the events into two groups.
- **replicate**: copies another gate’s threshold on the same channel, or
  calculates it on a reference population (for example the same marker
  on all CD4 T cells, then used on each CD4 subset).

[`recommend.algorithm()`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md)
(the “Recommend algorithm” button in the app) makes this choice from
what is known of the marker. A table shipped with the package gives, for
each cell type and marker, the expected percentage of positive cells,
the number of peaks and the brightness (1 to 10). A mostly negative
population gets robust_tail; one with two clear peaks a mixture; one
that is mostly positive the threshold of a population above it. A
daughter that is much brighter than the positive cells of its parent,
such as plasmablasts on CD38 among B cells, gets a 3-component mixture
cut above those cells. Populations are recognised by name; `cell.types`
says what the others are:

\
`gates`` ``<-`` ``model``$``gate.definitions`\
[`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)`(`` ``gates`` ``)`\
`chosen`` ``<-`` `[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md)`(`` ``gates``[[`` ``3`` ``]``]``, ``gates``, ``model``$``channel.map``,`\
`                               cell.types ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"CD4 memory/Tcm"`` ``=`` ``"CD4 Tconv CM"`` ``)`` ``)`\
`chosen``$``reason`

The ST1 gates are R lists in the earlier AutoGating format;
[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
converts them
([`convert.gate.definitions()`](https://drcytometer.github.io/AutoGating/reference/convert.gate.definitions.md))
and trains every gate on the pooled training events
(`ap$events.per.sample`, 50,000 per training sample). It also draws each
gate on the training events in `figures/training`.

\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap`` ``)`\
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)`(`` ``model``, ``"st1_output/st1.agmodel"``, ``fcs.setup``$``fcs.panel`` ``)`

A model saved from Honeychrome, or by
[`write.agmodel()`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md),
is used instead of the gate lists with `model.filename`. A FlowJo
workspace is imported with
[`import.flowjo.workspace()`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md);
its drawn gates can then be turned into calculated gates with
[`convert.imported.gates()`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md).

A model can also be made without drawn gates, from the populations
wanted. The plan lists them with every population they are gated from
and the markers that define each; edit it, for example to separate CD8 T
cell subsets by CD27 instead of CCR7, before building the model:

\
`markers`` ``<-`` ``fcs.setup``$``fcs.marker`\
[`gateable.populations`](https://drcytometer.github.io/AutoGating/reference/gateable.populations.md)`(`` ``markers``, ``fcs.setup``$``fcs.panel`` ``)`\
`plan`` ``<-`` `[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"CD4 Treg"``, ``"CD8 Tconv EM"`` ``)``, ``markers``, ``fcs.setup``$``fcs.panel`` ``)`\
`plan``[`` , `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"path"``, ``"gate_markers"`` ``)`` ``]`\
`from.names`` ``<-`` `[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)`(`` ``plan``, ``markers``, ``fcs.setup``$``fcs.panel`` ``)`\
`from.names`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``from.names`` ``)`

[`plan.hierarchy()`](https://drcytometer.github.io/AutoGating/reference/plan.hierarchy.md)
starts from names in a hierarchy of your own, and
[`plan.flowjo.hierarchy()`](https://drcytometer.github.io/AutoGating/reference/plan.flowjo.hierarchy.md)
from the names in a FlowJo workspace. Names that it does not understand
stay in the plan with a note, to be filled in or removed. For mouse
samples, give these functions `species = "mouse"`.
`detect.species( fcs.setup$fcs.marker )$species` tells the species from
the marker names. For human whole blood, give
[`build.gating.model()`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
`sample = "whole blood"`, so that the Cells gate keeps small
granulocytes.

Cell types that live in one tissue, such as microglia, are listed only
when the tissue is given:
`gateable.populations( ..., tissue = "Brain" )`.
`detect.tissue( files )` finds the tissues in file names such as
`Brain_mouse_001.fcs`. With several tissues in one experiment, a sample
whose name mentions another tissue does not get the population: CD11b+
cells with little CD45 are microglia in brain samples only. A sample
whose name mentions no tissue gets every population of the model.

## Editing in the app

[`autogating.app()`](https://drcytometer.github.io/AutoGating/reference/autogating.app.md)
opens the model in a browser. Its Setup page makes gates in four ways:
Auto gates the populations that the panel allows, Draw takes polygons,
rectangles and quadrants drawn on the events, Convert imports a FlowJo
workspace and Load opens an `.agmodel` file. A calculated gate is
proposed for each drawn or imported one. The Hierarchy page shows each
gate with its figure and an editor for its parent, channels,
populations, algorithm and settings; clicking a figure sets a manual
threshold. Changes to the gates can be undone. The app can also gate
every sample and compare groups of samples; without arguments it starts
from a folder of FCS files.

\
`edited`` ``<-`` `[`autogating.app`](https://drcytometer.github.io/AutoGating/reference/autogating.app.md)`(`` ``fcs.setup``, ``ap``, ``model`` ``)`\
`model`` ``<-`` ``edited``$``model`

## Gating every sample

[`run.autogating()`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
reads each sample, applies the model to it on its own (in parallel with
`worker.n > 1`) and writes three tables to `statistics.dir`: the count
and fraction of every population in every sample, the median of every
fluorescence channel in every population, and the status of every gate
in every sample (where its boundary came from, how far it moved, and any
flag).

\
`gating`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`\
[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``gating``$``status``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(`` ``flag`` ``)`` ``)`

With `figure.samples = TRUE` in the parameters, every gate is also drawn
on every sample.

## Comparing groups

[`differential.statistics()`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
compares groups of samples. Each population’s frequency is tested as the
log odds of an event being in the population rather than elsewhere in
its parent: this treats a change from 1% to 2% and from 49% to 66% alike
(both double the odds) and keeps rare populations from being swamped by
common ones. Marker medians are compared on the display scale. Both use
limma’s moderated t-tests, which borrow strength across populations,
with an optional pairing (the same individual in several groups) and
covariates. p-values are adjusted for the number of tests
(Benjamini-Hochberg).

\
`samples`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`` sample ``=`` ``gating``$``population.table``$``sample``, stringsAsFactors ``=`` ``FALSE`` ``)`\
`samples`` ``<-`` `[`unique`](https://rdrr.io/r/base/unique.html)`(`` ``samples`` ``)`\
`samples``$``group`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"control"``, ``"treated"`` ``)``[`` ``1`` ``+`` ``(`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(`` ``samples`` ``)`` ``)`` ``>`` ``12`` ``)`` ``]`\
\
`stats`` ``<-`` `[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)`(`` ``gating``, ``samples``, group.column ``=`` ``"group"``,`\
`                                  output.dir ``=`` ``"st1_output/differential"`` ``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(`` ``stats``$``frequencies``[`` ``stats``$``frequencies``$``significant``, ``]`` ``)`

The output folder holds the test tables, the values per sample, volcano
plots, maps of the significant differences and per-sample plots by
group.

`run.counts = TRUE` also compares cell counts relative to an anchor
population, such as live cells. For a number instead of groups,
[`trend.statistics()`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)
fits a straight line or a smooth curve:

\
`samples``$``age`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(`` ``20``, ``75``, length.out ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(`` ``samples`` ``)`` ``)`\
`trend`` ``<-`` `[`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)`(`` ``gating``, ``samples``, ``"age"``, unit ``=`` ``"years"`` ``)`

## Enrichment of immune states

[`immune.state.enrichment()`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)
asks whether an immune state, such as CD8 T-cell exhaustion, differs
between two groups of samples. A state is a list of cell types and
markers, each expected to be higher or lower. The function ranks every
population frequency and marker median by its difference between the
groups and tests whether the members of a state lie together at one end
of the ranking. This is gene set enrichment analysis with immune states
in place of gene sets. The p-value comes from repeating the calculation
with the sample labels shuffled, which needs at least 30 samples in the
two groups and 10 in each.

\
`matched`` ``<-`` `[`match.immune.states`](https://drcytometer.github.io/AutoGating/reference/match.immune.states.md)`(`` ``gating``, `[`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)`(`` ``"human"`` ``)`` ``)`\
`enriched`` ``<-`` `[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)`(`` ``gating``, ``samples``, species ``=`` ``"human"`` ``)`\
[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``enriched``$``states``, ``adj.P.Val`` ``<`` ``0.05`` ``)`\
[`write.enrichment.figures`](https://drcytometer.github.io/AutoGating/reference/write.enrichment.figures.md)`(`` ``enriched``, ``"st1_output/enrichment"`` ``)`

Look at `matched` first: it shows which population each row of the
library was matched to, and which rows the panel cannot measure. The
library shipped with the package is a draft;
`enrichment.library( file = )` reads your own.

[`trend.enrichment()`](https://drcytometer.github.io/AutoGating/reference/trend.enrichment.md)
does the same for a number, and
[`state.coherence()`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md)
asks whether the features of a state rise and fall together across the
samples of a group. This needs many samples: with fewer than 40 per
group only large differences are found.

\
`coherence`` ``<-`` `[`state.coherence`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md)`(`` ``gating``, ``samples``, ``enriched`` ``)`\
[`write.coherence.figures`](https://drcytometer.github.io/AutoGating/reference/write.coherence.figures.md)`(`` ``coherence``, ``"st1_output/enrichment"`` ``)`

## Report

[`write.result.report()`](https://drcytometer.github.io/AutoGating/reference/write.result.report.md)
puts the results in one HTML file that opens in any browser and prints
to PDF.

\
[`write.result.report`](https://drcytometer.github.io/AutoGating/reference/write.result.report.md)`(`` ``"st1_output/report.html"``, ``gating``, statistics ``=`` ``stats``,`\
`                     enrichment ``=`` ``enriched``, coherence ``=`` ``coherence`` ``)`
