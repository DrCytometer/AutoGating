# AutoGating

AutoGating gates flow cytometry data automatically and repeatably in R.
Name the populations you want, or give it a gating strategy, and it
calculates where each gate belongs from the cells. It then applies the
gates to every sample and compares your groups.

**[Read the documentation](https://drcytometer.github.io/AutoGating/)**

![The Hierarchy page of the AutoGating
app.](reference/figures/README-app.png)

The Hierarchy page of the AutoGating app.

## What it does

- **Makes gates in four ways:** from the names of the populations, from
  a FlowJo workspace, by drawing, or from a saved model.
- **Calculates every threshold from the data**, with a method that fits
  the marker: a mixture of two populations, a tail beyond the negative
  cells, or something between.
- **Uses the same gates on every sample**, so that a difference between
  samples is not a difference in gating.
- **Tests your question:** differences between groups, trends with age,
  dose or time, enrichment of known immune states, and whether the
  features of a state move together.
- **Works with or without code.** There is a shiny app interface you can
  use, and it writes an R script of what it did so you can repeat it
  later.

Models are saved as `.agmodel` files, which also open in
[Honeychrome](https://github.com/Cytkit/honeychrome).

## The central ideas

**A gate is a rule, not a position.** “The point where the CD4-negative
and CD4-positive cells cross” can be calculated again on any data. A
line drawn at 10,000 cannot.

**Gates are calculated on good training samples and then kept.** The
training samples are pooled, so the thresholds rest on many cells.
Donors who really differ still come out different:

![One threshold for CD57 on CD8 T cells, calculated on all samples
pooled and applied to each: 19%, 21% and 36% are
positive.](reference/figures/README-threshold.png)

One threshold for CD57 on CD8 T cells, calculated on all samples pooled
and applied to each: 19%, 21% and 36% are positive.

**Human input is best.** Every gate is drawn on the training cells. A
calculated gate is repeatable, but it can still be wrong, so you need to
check that you’re setting it up right.

## Installation

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(`` ``"pak"`` ``)`\
`pak``::`[`pak`](https://rdrr.io/pkg/pak/man/pak.html)`(`` ``"DrCytometer/AutoGating"`` ``)`\
\
`# for the app`\
`pak``::`[`pak`](https://rdrr.io/pkg/pak/man/pak.html)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"shiny"``, ``"DT"``, ``"shinyFiles"``, ``"shinyjs"``, ``"callr"``, ``"ps"`` ``)`` ``)`\
\
`# for counts tested with edgeR, and for predicting groups and age`\
`pak``::`[`pak`](https://rdrr.io/pkg/pak/man/pak.html)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"edgeR"``, ``"glmnet"``, ``"ranger"`` ``)`` ``)`

AutoGating needs R 4.1 or later. The FCS files have to be unmixed or
compensated. For spectral data, use
[AutoSpectral](https://drcytometer.github.io/AutoSpectral/), Honeychrome
or the software of the instrument first.

## Quick start

In the app:

\
[`library`](https://rdrr.io/r/base/library.html)`(`` `[`AutoGating`](https://drcytometer.github.io/AutoGating/)` ``)`\
[`autogating.app`](https://drcytometer.github.io/AutoGating/reference/autogating.app.md)`(`` dir ``=`` ``"~/my_experiment"`` ``)`

In a script:

\
[`library`](https://rdrr.io/r/base/library.html)`(`` `[`AutoGating`](https://drcytometer.github.io/AutoGating/)` ``)`\
\
`ap`` ``<-`` `[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)`(`\
`    cytometer           ``=`` ``"aurora"``,            ``# or "symphony", "fortessa", "id7000"`\
`    data.dir            ``=`` ``"fcs"``,`\
`    panel.filename      ``=`` ``"panel.csv"``,         ``# dye, antigen, type`\
`    experiment.filename ``=`` ``"experiment.csv"``,    ``# filename, sample, gate.calculation, donor`\
`    statistics.dir      ``=`` ``"statistics"``,`\
`    figure.dir          ``=`` ``"figures"`\
`)`\
\
`# read the training samples and set the display scales`\
`fcs.setup`` ``<-`` `[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)`(`` ``ap`` ``)`\
`fcs.setup`` ``<-`` `[`auto.transform`](https://drcytometer.github.io/AutoGating/reference/auto.transform.md)`(`` ``fcs.setup`` ``)`\
`ap``        ``<-`` ``fcs.setup``$``ap`\
\
`# make gates from the names of the populations, and train them`\
`markers`` ``<-`` ``fcs.setup``$``fcs.channel.map`\
`panel``   ``<-`` ``fcs.setup``$``fcs.panel`\
`plan``    ``<-`` `[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"CD4 Treg"``, ``"CD8 Tconv EM"``, ``"Plasmablast"`` ``)``,`\
`                             ``markers``, ``panel`` ``)`\
`model``   ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, `[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)`(`` ``plan``, ``markers``, ``panel`` ``)`` ``)`\
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)`(`` ``model``, ``"model.agmodel"``, ``panel`` ``)`\
\
`# gate every sample, and compare the groups`\
`gating``  ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`\
`stats``   ``<-`` `[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)`(`` ``gating``, ``"samples.csv"``, group.column ``=`` ``"group"``,`\
`                                    output.dir ``=`` ``"differential"`` ``)`

[`create.panel.file()`](https://drcytometer.github.io/AutoGating/reference/create.panel.file.md)
and
[`create.experiment.file()`](https://drcytometer.github.io/AutoGating/reference/create.experiment.file.md)
draft the two CSV files from your FCS files.

## Documentation

| Start here |  |
|----|----|
| [The AutoGating App](https://drcytometer.github.io/AutoGating/articles/01_AutoGating_App.html) | The whole workflow without code |
| [Scripted Workflow](https://drcytometer.github.io/AutoGating/articles/02_Scripted_workflow.html) | The same in R |
| [Input Files and Scales](https://drcytometer.github.io/AutoGating/articles/03_Inputs_and_scales.html) | Panel, experiment file and display scales |

| Gating |  |
|----|----|
| [Making Gates](https://drcytometer.github.io/AutoGating/articles/04_Making_gates.html) | From names, FlowJo, drawings or a model |
| [Gate Types](https://drcytometer.github.io/AutoGating/articles/05_Gate_types.html) | Each type with a picture and when to use it |
| [Threshold Algorithms](https://drcytometer.github.io/AutoGating/articles/06_Threshold_algorithms.html) | Which method for which marker |
| [Training Samples and Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.html) | Which samples to train on, and how to handle batches |
| [Checking the Gates](https://drcytometer.github.io/AutoGating/articles/08_Checking_the_gates.html) | Figures, stability, FMO controls and sample quality |

| Statistics |  |
|----|----|
| [Comparing Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.html) | Patients and controls, before and after |
| [Trends](https://drcytometer.github.io/AutoGating/articles/10_Trends.html) | Age, dose and time |
| [Flow Set Enrichment](https://drcytometer.github.io/AutoGating/articles/11_Flow_set_enrichment.html) | Known immune states |
| [Coherence](https://drcytometer.github.io/AutoGating/articles/12_Coherence.html) | Do the features of a state move together? |
| [Exploring and Reporting](https://drcytometer.github.io/AutoGating/articles/13_Explore_and_report.html) | Maps of samples, prediction, reports |

| How it works |  |
|----|----|
| [How the Maths Works](https://drcytometer.github.io/AutoGating/articles/14_How_the_maths_works.html) | The formulas |
| [Acknowledgements and References](https://drcytometer.github.io/AutoGating/articles/15_Acknowledgements_and_references.html) | Sources and funding |

## Licence

Copyright (C) 2026 Oliver Burton. AutoGating is free software under the
[GNU Affero General Public
License](https://www.gnu.org/licenses/agpl-3.0.html), version 3 or any
later version, the same licence as
[AutoSpectral](https://drcytometer.github.io/AutoSpectral/), which it
uses. You may use, change and share it. If you share a changed version,
or let others use one over a network, offer them its source code under
the same licence. Versions up to 0.5.2 were released under the MIT
licence and stay available under it.

## Problems and questions

Please open an [issue](https://github.com/DrCytometer/AutoGating/issues)
with the version of the package, the message you got and, if you can,
the figure of the gate.

## References

- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A* 105:430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)
- Park LM, Lannigan J, Jaimes MC (2020). OMIP-069: forty-color full
  spectrum flow cytometry panel for deep immunophenotyping of major cell
  subsets in human peripheral blood. *Cytometry A* 97:1044-1051.
  [doi:10.1002/cyto.a.24213](https://doi.org/10.1002/cyto.a.24213)

The figures show the data of OMIP-069 version 2. The full list of
references is in the
[documentation](https://drcytometer.github.io/AutoGating/articles/15_Acknowledgements_and_references.html).

## Funding

This work has received funding from the KU Leuven C1 program, the
European Union’s Horizon 2020 research and innovation programme under
grant agreement No 874707 (EXIMIOUS), Wellcome Investigator Award,
222442/A/21/Z and UKRI Proactive Vaccinology Award, MR/Y004450/1
(IMMPROVE).
