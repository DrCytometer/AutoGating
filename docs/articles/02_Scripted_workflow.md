# 02 Scripted Workflow

This page runs a whole analysis from an R script: read the files, make
the gates, train them, gate every sample, and test for differences
between groups. The app does the same steps with buttons, and writes a
script like this one for each run (see [The AutoGating
App](https://drcytometer.github.io/AutoGating/articles/01_AutoGating_App.md)).

The example is version 2 of OMIP-069, a 40-colour panel for human blood
cells recorded on a Cytek Aurora (Park et al. 2024). The files are
unmixed FCS files. AutoGating does not unmix: unmix spectral data first,
for example with
[AutoSpectral](https://drcytometer.github.io/AutoSpectral/).

## The short version

\
[`library`](https://rdrr.io/r/base/library.html)`(`` `[`AutoGating`](https://drcytometer.github.io/AutoGating/)` ``)`\
\
`# 1. Say where everything is`\
`ap`` ``<-`` `[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)`(`\
`    cytometer           ``=`` ``"aurora"``,`\
`    data.dir            ``=`` ``"fcs"``,`\
`    panel.filename      ``=`` ``"panel.csv"``,`\
`    experiment.filename ``=`` ``"experiment.csv"``,`\
`    statistics.dir      ``=`` ``"statistics"``,`\
`    figure.dir          ``=`` ``"figures"`\
`)`\
\
`# 2. Read the training samples and set the display scales`\
`fcs.setup`` ``<-`` `[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)`(`` ``ap`` ``)`\
`fcs.setup`` ``<-`` `[`auto.transform`](https://drcytometer.github.io/AutoGating/reference/auto.transform.md)`(`` ``fcs.setup`` ``)`\
`ap``        ``<-`` ``fcs.setup``$``ap`\
\
`# 3. Make the gates from the names of the populations`\
`markers`` ``<-`` ``fcs.setup``$``fcs.channel.map`\
`panel``   ``<-`` ``fcs.setup``$``fcs.panel`\
`plan``    ``<-`` `[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"CD4 Treg"``, ``"CD8 Tconv EM"``, ``"NK"``, ``"Plasmablast"`` ``)``,`\
`                             ``markers``, ``panel`` ``)`\
`model``   ``<-`` `[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)`(`` ``plan``, ``markers``, ``panel`` ``)`\
\
`# 4. Train them, and save the model`\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model`` ``)`\
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)`(`` ``model``, ``"blood.agmodel"``, ``panel`` ``)`\
\
`# 5. Gate every sample`\
`gating`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`\
\
`# 6. Check the samples and compare the groups`\
`quality`` ``<-`` `[`sample.qc`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md)`(`` ``gating``, ``ap``, ``panel`` ``)`\
`stats``   ``<-`` `[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)`(`` ``gating``, ``"samples.csv"``, group.column ``=`` ``"group"``,`\
`                                    output.dir ``=`` ``"differential"`` ``)`

The rest of the page goes through the steps one at a time.

## 1. Parameters

[`get.autogating.param()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
collects the settings in one list. `cytometer` is one of `"aurora"`,
`"id7000"`, `"symphony"` or `"fortessa"`. It sets the top of the scales
and the ranges of the figures. If your instrument is not listed, start
from the one with the nearest range and set the scales yourself, as
described in [Input Files and
Scales](https://drcytometer.github.io/AutoGating/articles/03_Inputs_and_scales.md).

These are the settings you are most likely to change:

| Setting | Default | What it does |
|----|----|----|
| `events.per.sample` | 50000 | Events taken from each training sample. Every sample gives the same number, so a large file does not outweigh the others. |
| `stability.splits` | 10 | How many times the training donors are divided into halves to test the gates. 0 skips the test. |
| `figure.training` | `TRUE` | Draw every gate on the training events. |
| `figure.samples` | `FALSE` | Draw every gate on every sample. Slow, but useful for the final run. |
| `time.qc` | `FALSE` | Remove events recorded while the flow was disturbed. |
| `borrow.below` | 1000 | A tail threshold with fewer events than this is calculated on a larger population above it. |
| `stacked.separator` | `"_"` | The sign between the markers of a channel that carries several, such as `"/"` for `CD4/IgM`. |
| `worker.n` | 1 | Samples gated at the same time. |
| `seed` | 20180101 | Makes the random choice of events repeatable. |

## 2. Read the data

[`setup.autogating()`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
reads the samples marked for training in the experiment file. The other
samples are read one at a time when they are gated, so the size of the
study does not matter for memory.

[`auto.transform()`](https://drcytometer.github.io/AutoGating/reference/auto.transform.md)
chooses the scale of each channel from the data. If you have a FlowJo
workspace or a SpectroFlo experiment with scales you like, use those
instead:

\
`fcs.setup`` ``<-`` `[`import.transform`](https://drcytometer.github.io/AutoGating/reference/import.transform.md)`(`` ``fcs.setup``, ``"template.wsp"`` ``)`

Always set the scales before training. Thresholds are calculated on the
display scale, so a poor scale gives a poor gate.

## 3. Make the gates

There are four ways, and they can be mixed. All of them give the same
kind of model.

| You have | Use |
|----|----|
| Only a panel | [`plan.populations()`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md) and [`build.gating.model()`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md) |
| A FlowJo workspace or template | [`import.flowjo.workspace()`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md) and [`convert.imported.gates()`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md) |
| A saved model | [`read.agmodel()`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md) |
| Exact gates in mind | Gate definitions in R, or draw them in the app |

They are described in [Making
Gates](https://drcytometer.github.io/AutoGating/articles/04_Making_gates.md).

## 4. Train

[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
calculates every gate on the pooled training events and draws each one
in `figures/training`. **Look at these figures before going on.** The
function also prints which thresholds it moved or took from another
population.

Saving the model with
[`write.agmodel()`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)
keeps the gates, their settings, the calculated thresholds and the
scales in one file. The same file opens in the app and in
[Honeychrome](https://github.com/Cytkit/honeychrome).

## 5. Gate every sample

[`run.autogating()`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
applies the model to each sample and writes these tables to
`statistics`:

| File | Contents |
|----|----|
| Population statistics | Number of events of each population in each sample, and its fraction of the parent |
| Medians | Median of each marker in each population, on the display scale and in raw units |
| Gate status | For every gate in every sample: where the threshold came from, how far it moved, and any flag |
| Control check | With control files: how many of their cells lie above each gate ([Checking the Gates](https://drcytometer.github.io/AutoGating/articles/08_Checking_the_gates.md)) |
| Marker combinations | With chosen markers: cells of every combination ([Comparing Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md)) |

By default the same trained thresholds are used on every sample. With
several batches, train once in each:
[`define.gates.by.batch()`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)
returns one model per batch, and
[`run.autogating()`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
takes them in place of the single model. This is discussed in [Training
Samples and
Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.md).

Gates that need attention are the ones with a flag:

\
[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``gating``$``status``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(`` ``flag`` ``)`` ``)`

## 6. Statistics

The sample table needs a `sample` column with the names used in the
experiment file, and one column for each thing you want to compare or
adjust for:

    sample,group,age,batch
    S01,control,34,batch1
    S02,control,61,batch1
    S21,patient,45,batch1

What you can then ask:

| Question | Function | Page |
|----|----|----|
| Do the groups differ? | [`differential.statistics()`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md) | [Comparing Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md) |
| Does anything follow age, dose or time? | [`trend.statistics()`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md) | [Trends](https://drcytometer.github.io/AutoGating/articles/10_Trends.md) |
| Do many small changes add up to a known immune state? | [`immune.state.enrichment()`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md), [`trend.enrichment()`](https://drcytometer.github.io/AutoGating/reference/trend.enrichment.md) | [Flow Set Enrichment](https://drcytometer.github.io/AutoGating/articles/11_Flow_set_enrichment.md) |
| Do the features of a state rise and fall together? | [`state.coherence()`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md) | [Coherence](https://drcytometer.github.io/AutoGating/articles/12_Coherence.md) |
| Do samples group together, can the group be predicted? | [`sample.pca()`](https://drcytometer.github.io/AutoGating/reference/sample.pca.md), [`group.prediction()`](https://drcytometer.github.io/AutoGating/reference/group.prediction.md) | [Exploring and Reporting](https://drcytometer.github.io/AutoGating/articles/13_Explore_and_report.md) |

## Using a saved model on new data

Once a model works for a panel, there is no need to build it again. Read
it, train it on the new data and run:

\
`model``  ``<-`` `[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md)`(`` ``"blood.agmodel"``, ``panel`` ``)`\
`model``  ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model``, retrain ``=`` ``TRUE`` ``)`\
`gating`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`

`panel` is needed because the file stores channels by their dye, and the
panel says which marker each dye is. With `retrain = TRUE` all
thresholds are calculated again on the new training samples. Without it,
the stored thresholds are used as they are. Which to choose is the
subject of [Training Samples and
Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.md).

## References

- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)
