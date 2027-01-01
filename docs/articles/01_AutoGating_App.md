# 01 The AutoGating App

The app does everything the package does, without writing code. This
page follows one experiment from the FCS files to the report.

## Install and start

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"shiny"``, ``"DT"``, ``"shinyFiles"``, ``"shinyjs"``, ``"callr"``, ``"ps"`` ``)`` ``)`\
\
[`library`](https://rdrr.io/r/base/library.html)`(`` `[`AutoGating`](https://drcytometer.github.io/AutoGating/)` ``)`\
[`autogating.app`](https://drcytometer.github.io/AutoGating/reference/autogating.app.md)`(`` dir ``=`` ``"~/my_experiment"`` ``)`

`dir` is the folder the app starts in. It keeps its place in a small
file there (`autogating_app_state.rds`), so you can close the app and go
on later. **Start afresh** in the top bar forgets the earlier session.

You need:

- unmixed or compensated **FCS files** in one folder,
- the **marker names**, either in the files or typed into the app,
- the **cytometer**, chosen in the top bar.

The pages run from left to right in the order of the work. The black
panel on the left of a page holds its settings and short instructions.
**Notes and warnings** at the bottom collects messages, so open it if
something looks odd.

## 1. Data

![The Data page.](figures/App/data.png)

The Data page.

1.  Choose the **folder of FCS files**. One row per file and one row per
    channel appear.
2.  In **Samples**, say which samples to train on, and fill in donor,
    batch and group. Select several rows to change them together.
    Double-click a cell to change one value. If you have FMO or
    unstimulated files, fill in **Control for** with the markers each is
    negative for. They then check the gates and take no part in the
    training.
3.  In **Panel**, check the marker of each channel and its type:
    `lineage` for markers that define populations, `activation` for
    markers you want to measure on them.
4.  Press **Load the experiment**.
5.  If you ticked **time QC**, a card appears for samples whose signal
    keeps jumping. Time QC keeps such jumps because they look usual for
    the file. Press **Check every sample** to list them, each with a
    proposed second cut in amber. Choose **Make the second cut** or
    **Keep these events** for each, then press **Use the decisions**.

Which samples to train on is discussed in [Training Samples and
Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.md).
For a first try, use them all.

## 2. Transforms

![The Transforms page.](figures/App/transforms.png)

The Transforms page.

Each channel is shown with its scale. The scales were fitted to the data
when you loaded the experiment, unless you gave a transformation CSV. If
you have a FlowJo workspace or a SpectroFlo experiment, load its scales
at the top left. Otherwise look through the channels. The negative cells
should form one smooth peak, with little piled up at the left edge.
Change **W** if they do not (see [Input Files and
Scales](https://drcytometer.github.io/AutoGating/articles/03_Inputs_and_scales.md)).

Do this before making gates.

## 3. Setup

There are four ways to make the gates, chosen at the top of the page.

### Auto: from the names of the populations

![Setup, Auto. Left: populations the panel can gate. Right: the
plan.](figures/App/auto.png)

Setup, Auto. Left: populations the panel can gate. Right: the plan.

1.  Choose the species, and the tissue if it is not blood. Choose
    **Whole blood** only if the red cells were lysed and the
    granulocytes are still there. If your panel has several markers on
    one fluorophore, choose the sign you write between them under
    **Stacked markers written with**. The line below it lists the
    channels read that way.
2.  The left table lists every population your panel can gate. Select
    rows and press **Add selected**, or **Add all**.
3.  The plan on the right shows the markers of each population.
    Double-click them to change a definition.
4.  Add a population of your own below the plan, if needed.
5.  Press **Build the gates**.

### Draw

![Setup, Draw. Shapes drawn on the training
events.](figures/App/draw.png)

Setup, Draw. Shapes drawn on the training events.

Draw polygons, rectangles or quadrants on any population. The app
proposes a calculated gate for each shape. You can take the proposal, or
keep the shape as drawn.

### Convert a FlowJo workspace

![Setup, Convert. Each channel of the workspace is matched to one here.
The workspace is the one that comes with
OMIP-102.](figures/App/convert.png)

Setup, Convert. Each channel of the workspace is matched to one here.
The workspace is the one that comes with OMIP-102.

Choose the workspace, and the group or sample with the gates. Correct
any channel that was not matched. After the import, each drawn gate gets
a proposal for a calculated one, with a comparison of the two.

### Load a saved model

Open an `.agmodel` file. Use this for the second batch, or for the next
study with the same panel.

The four ways are described in [Making
Gates](https://drcytometer.github.io/AutoGating/articles/04_Making_gates.md).

## 4. Hierarchy

![The Hierarchy page with the memory gate of CD8 T
cells.](figures/App/hierarchy.png)

The Hierarchy page with the memory gate of CD8 T cells.

**This is the page to spend time on.** Click each gate in turn and look
at its figure. On the right you can change:

- the algorithm (**Recommend algorithm** proposes one and says why),
- the settings of each threshold,
- the names of the quadrants, where giving two quadrants the same name
  joins them.

Click the figure to put a threshold there by hand. Press **Apply** after
a change. **Undo** in the top bar takes it back.

## 5. Train

![The Train page.](figures/App/train.png)

The Train page.

Gates are calculated as soon as they are made. Press **Calculate every
gate** after loading a model from another batch, or after changing the
training samples.

**Tail strictness** sets how many negative cells the tail thresholds of
all gates allow: 0.01% (the default), 0.1%, 1% or 5%. The gate list
shows the value each gate uses, marked “own” where a gate has its own.
See [Threshold
Algorithms](https://drcytometer.github.io/AutoGating/articles/06_Threshold_algorithms.md).

**Test the gates between donors** shows which gates depend on who was in
the training. **Draw every gate** shows all figures together. See
[Checking the
Gates](https://drcytometer.github.io/AutoGating/articles/08_Checking_the_gates.md).

Three cards below the list of gates are optional:

- **Batches** calculates every gate once in each batch and lists how far
  each threshold moved. Click a row to see that gate in every batch. A
  gate that went wrong in one batch can keep the gate of all batches.
  The run then uses the gates of each sample’s batch. See [Training
  Samples and
  Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.md).
- **Controls** counts the cells of your FMO and unstimulated files above
  each gate on their marker, and flags gates with a high background.
- **Marker combinations** chooses markers, such as IFNg, IL-2 and TNF on
  CD8 T cells, whose combinations the run should count. See [Comparing
  Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md).

## 6. Run

![A run in progress.](figures/App/run.png)

A run in progress.

**Start the run** gates every sample on all of its cells. Each run gets
its own folder, with the tables, the model and a script
`run_autogating.R` that repeats the run without the app.

The run is a separate program. You can close the app, and open the run
folder again later to see how far it is.

## 7. Results

![The Results page after a comparison of two
groups.](figures/App/results.png)

The Results page after a comparison of two groups.

The top of the page shows the percentage of each population in each
sample, gates with a flag, and the quality of the samples. **Check these
before the statistics.** The controls and the marker combinations have a
card of their own when the run has any.

Then choose the group column, the reference group and the columns to
adjust for, and press **Run the statistics**. Choose **Trend with a
number** for age, dose or time. See [Comparing
Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md)
and
[Trends](https://drcytometer.github.io/AutoGating/articles/10_Trends.md).

## 8. Populations

![PD-1+ CD8 T cells on the Populations page. Top: pooled cells of each
group, with the gate. Bottom: every
sample.](figures/App/populations.png)

PD-1+ CD8 T cells on the Populations page. Top: pooled cells of each
group, with the gate. Bottom: every sample.

Click a row or a point on the Results page to come here. The page shows
the cells and the gate behind each result. A significant result whose
gate looks wrong is not a result.

## 9. Explore

![The Explore page.](figures/App/explore.png)

The Explore page.

A map of the samples, models that predict the group, and the immune age.
See [Exploring and
Reporting](https://drcytometer.github.io/AutoGating/articles/13_Explore_and_report.md).

## 10. Enrichment

![The Enrichment page.](figures/App/enrichment.png)

The Enrichment page.

Tests known immune states, and whether their features move together.
Look at the table **Cell types of the populations** first, and correct
any that were not recognised. See [Flow Set
Enrichment](https://drcytometer.github.io/AutoGating/articles/11_Flow_set_enrichment.md)
and
[Coherence](https://drcytometer.github.io/AutoGating/articles/12_Coherence.md).

## 11. Export

![The Export page.](figures/App/export.png)

The Export page.

Write the report, save the model for the next batch or study, and save
the scales and the figures.

## About the example

The pictures show 40 simulated samples made from OMIP-069 version 2
(Park et al. 2024), described in [Comparing
Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md).
One model, trained on the first batch, was used on all of them, so the
numbers differ slightly from those on the other pages, where each batch
was trained. These data are very stable. With several batches of your
own, train the model again in each one (see [Training Samples and
Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.md)).

## References

- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)
- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A* 105:430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
