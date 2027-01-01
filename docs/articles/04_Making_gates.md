# 04 Making Gates

A model is a tree of gates. Each gate says **how** its boundary should
be found (“where the negative and positive cells cross”), not where it
is. This page shows the ways to make that tree. What each kind of gate
looks like is on the next page, [Gate
Types](https://drcytometer.github.io/AutoGating/articles/05_Gate_types.md).

## From the names of the populations

With only a panel, ask what it can gate:

\
`markers`` ``<-`` ``fcs.setup``$``fcs.channel.map`\
`panel``   ``<-`` ``fcs.setup``$``fcs.panel`\
[`gateable.populations`](https://drcytometer.github.io/AutoGating/reference/gateable.populations.md)`(`` ``markers``, ``panel`` ``)`

Pick the populations you want. The plan adds every population they are
gated from:

\
`plan`` ``<-`` `[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"CD4 Treg"``, ``"CD8 Tconv EM"``, ``"CD56bright NK"`` ``)``, ``markers``, ``panel`` ``)`\
`plan``[`` , `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"path"``, ``"gate_markers"`` ``)`` ``]`

`gate_markers` holds the definition of each population within its
parent, for example `CD45RA-;CCR7-` for effector memory cells. The plan
is a normal data frame. Edit it if you define a population differently,
then build and train the model:

\
`model`` ``<-`` `[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)`(`` ``plan``, ``markers``, ``panel`` ``)`\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model`` ``)`

The definitions come from a table of cell types shared with Honeychrome.
The choice of algorithm for each threshold comes from a second table
with the expected share of positive cells for each marker and cell type
([`marker.expression()`](https://drcytometer.github.io/AutoGating/reference/marker.expression.md)).

![First steps of an OMIP-069 (version 2) model made from the panel
alone, with no drawn gates. The figures are the ones that define.gates()
writes.](figures/Gates/names_only_hierarchy.png)

First steps of an OMIP-069 (version 2) model made from the panel alone,
with no drawn gates. The figures are the ones that
[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
writes.

### Details worth knowing

- **Several markers on one fluorophore**: write them in one antigen
  name, such as `CD4_IgM`. For another sign, set `stacked.separator` in
  the parameters ([Input Files and
  Scales](https://drcytometer.github.io/AutoGating/articles/03_Inputs_and_scales.md)).
- **Mouse**: give `species = "mouse"`.
  `detect.species( markers )$species` tells the species from the marker
  names.
- **Whole blood**: give `sample = "whole blood"` to
  [`build.gating.model()`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md),
  so that the Cells gate keeps small granulocytes. Do not use it for
  isolated mononuclear cells, where it lets in debris.
- **Tissues**: some cells are listed only for their tissue, such as
  microglia with `tissue = "Brain"`.
- **Backgating**: these models are trained in rounds. After the first,
  each population is looked up again without the marker of a gate above
  it. If the gate cuts through the population, its threshold is moved to
  the edge of that population. The moves are printed during training. In
  OMIP-069 version 2, the first CD45 threshold lost 61% of the
  conventional dendritic cells, which carry less CD45 than lymphocytes,
  and the corrected one lost 1%.

### How good are the results?

We compared these models with gates drawn by hand, using the F1 score of
each population (1 means the same cells, 0 means none in common). The
average was 0.86 for OMIP-102 and 0.79 for OMIP-69. **These numbers are
not an independent test**, because the same data sets were used to
develop the default settings. In OMIP-69 the central memory CD8 T cells,
and in both the innate lymphoid cells, agree poorly. Expect a good first
draft that needs checking, not a finished strategy.

## From a FlowJo workspace

\
`fcs.setup`` ``<-`` `[`import.transform`](https://drcytometer.github.io/AutoGating/reference/import.transform.md)`(`` ``fcs.setup``, ``"template.wsp"`` ``)`\
`imported``  ``<-`` `[`import.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md)`(`` ``"template.wsp"``, ``fcs.setup``, ``ap`` ``)`\
`imported``$``mapping`

`mapping` shows which FlowJo parameter was matched to which marker. At
this point the gates are applied exactly as you drew them. To turn them
into calculated gates:

\
`converted`` ``<-`` `[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md)`(`` ``imported``$``gate.definitions``,`\
`                                     `[`training.set`](https://drcytometer.github.io/AutoGating/reference/training.set.md)`(`` ``fcs.setup``, ``ap`` ``)``$``data``,`\
`                                     transforms ``=`` ``fcs.setup``$``ap``$``transform.params``,`\
`                                     panel      ``=`` ``fcs.setup``$``fcs.panel`` ``)`\
`converted``$``proposals`\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, model ``=`` `[`new.agmodel`](https://drcytometer.github.io/AutoGating/reference/new.agmodel.md)`(`` ``converted``$``gate.definitions`` ``)`` ``)`

For each drawn gate the function tries the calculated gates that could
replace it and proposes the one that selects the most similar cells.
`agreement` is the F1 score between the two. Look at every gate below
0.8. A low score has two common causes:

- the shape cannot be made from thresholds, so it is better kept as
  drawn;
- the drawn gate was in an odd place, and the calculated one is better.

A workspace can also be used for its names only, ignoring where the
gates were drawn:
`plan.flowjo.hierarchy( "template.wsp", markers, panel )`.

![The Convert page of the app matches each channel of the workspace,
here the one that comes with OMIP-102, to a channel of your files. The
gates follow below it, each with the calculated gate proposed for
it.](figures/App/convert.png)

The Convert page of the app matches each channel of the workspace, here
the one that comes with OMIP-102, to a channel of your files. The gates
follow below it, each with the calculated gate proposed for it.

## Drawing in the app

On the Setup page, choose Draw. Draw polygons, rectangles or quadrants
on the training events. The app proposes a calculated gate for each, as
for FlowJo gates, and you choose which to keep.

## Adding a gate in R

A gate is a list. This one finds PD-1+ cells among CD8 T cells, where
`parent.gate` and `parent.popul` name the gate and the population it
starts from:

\
`pd1`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`    gate.name     ``=`` ``"CD8 PD1"``,`\
`    gate.number   ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(`` ``model``$``gate.definitions`` ``)`` ``+`` ``1``,`\
`    gate.type     ``=`` ``"1dsep"``,`\
`    gate.marker.x ``=`` ``"PD1"``,`\
`    gate.marker.y ``=`` ``"CD45"``,`\
`    parent.gate   ``=`` ``"CD4 & CD8"``,`\
`    parent.popul  ``=`` ``"CD8"``,`\
`    populations   ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(```  `PD1+`  ```=`` `[`list`](https://rdrr.io/r/base/list.html)`(`` label ``=`` ``"PD1+"``, region ``=`` ``"above"`` ``)`` ``)``,`\
`    algorithm     ``=`` ``"blend"``,`\
`    gate.param    ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``)`\
`)`\
`model``$``gate.definitions`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``model``$``gate.definitions``, `[`list`](https://rdrr.io/r/base/list.html)`(`` ``pd1`` ``)`` ``)`\
\
`chosen`` ``<-`` `[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md)`(`` ``pd1``, ``model``$``gate.definitions``, ``model``$``channel.map`` ``)`\
`chosen``$``reason`\
`model``$``gate.definitions``[[`` `[`length`](https://rdrr.io/r/base/length.html)`(`` ``model``$``gate.definitions`` ``)`` ``]``]`` ``<-`` ``chosen``$``gate.def`\
\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model`` ``)`

Only gates without a stored threshold are trained, so the others stay as
they were. The names to use for `parent.gate` and `parent.popul` are in
the columns of the population table, `gating$population.table`.

The `region` of a population is:

| Gate | Regions |
|----|----|
| One threshold (`1dsep`) | `below` or `above` |
| Two thresholds (`2dsep`) | `x-y-`, `x+y-`, `x-y+`, `x+y+`, or several joined: `x+y-|x+y+` |
| Polygon (`free`, `singlets`) | `inside` or `outside` |

Write these exactly. Naming the populations with their sign (`PD1+`)
matters too, because
[enrichment](https://drcytometer.github.io/AutoGating/articles/11_Flow_set_enrichment.md)
reads the marker and its sign from the name.

## Keeping a model

\
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)`(`` ``model``, ``"blood.agmodel"``, ``panel`` ``)`\
`model`` ``<-`` `[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md)`(`` ``"blood.agmodel"``, ``panel`` ``)`

The file is plain text. Share it with a paper or between laboratories:
it holds every gate, algorithm, setting, threshold and scale.
