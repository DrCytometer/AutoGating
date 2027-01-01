# 07 Training Samples and Batches

AutoGating calculates its gates on a set of training samples and applies
them to the whole study. So there are two choices to make: which samples
to train on, and whether to train once or once per batch. A batch is a
set of samples stained and recorded together.

## In short

1.  **Train on good samples that represent the study.** You do not need
    all of them.
2.  **One batch:** train once and use the same gates on every sample.
3.  **Several batches:** make one model and train it again in each batch
    ([`define.gates.by.batch()`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)).
    For most studies this matters a lot. Then look at the training
    figures of each batch.
4.  **Put every group in every batch.** If all patients are in one batch
    and all controls in another, no way of gating can separate the
    disease from the batch.
5.  **Do not recalculate gates on each sample** unless you are sure that
    the differences between samples are technical.

The rest of the page gives the reasons and the code.

## Which samples to train on

Mark the training samples with `TRUE` in the `gate.calculation` column
of the experiment file, or tick them on the Data page of the app. The
same number of events is taken from each, so a large file does not
outweigh the others.

| Leave out | Keep in |
|----|----|
| Samples with low viability, clogs or failed staining | Every batch |
| Files with very few cells | Every group: patients and controls, treated and untreated |
| Single-stain, FMO and unstimulated controls | Several donors, more if a marker differs much between people |
|  | Samples that contain the rare populations you want to gate |

**All samples, or only the best?** Every sample may be used if all are
of good quality. If some are poor, leave them out of the training: dead
cells and staining failures widen the negative population, which pushes
a threshold up for everyone. But do not choose only the samples that
look cleanest if they all come from one group or one batch. The gates
then fit that group.

This advice has been tested extensively with earlier versions of
AutoGating.

To find the poor samples, gate everything once and use
[`sample.qc()`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md):

\
`gating``  ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`\
`quality`` ``<-`` `[`sample.qc`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md)`(`` ``gating``, ``ap``, ``panel`` ``)`\
[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``quality``, ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(`` ``flag`` ``)`` ``)`

It flags samples with less than half viable cells, samples that lost
more than a fifth of their events to time cleaning, and samples far from
the others. Set `gate.calculation` to `FALSE` for these and train again.

Give the `donor` column when a donor gave several samples. The stability
test then divides people, not tubes (see [Checking the
Gates](https://drcytometer.github.io/AutoGating/articles/08_Checking_the_gates.md)).

## One threshold for every donor

![A single threshold for CD57 on CD8 T cells, calculated on all samples
pooled and applied to each. The samples differ in how many cells are
positive (19%, 21% and 36%), and the shared threshold shows it. The last
two are fresh and frozen cells of the same
person.](figures/Workflow/one_threshold_every_donor.png)

A single threshold for CD57 on CD8 T cells, calculated on all samples
pooled and applied to each. The samples differ in how many cells are
positive (19%, 21% and 36%), and the shared threshold shows it. The last
two are fresh and frozen cells of the same person.

Donors who really differ should come out different. A shared threshold
keeps that difference. It also makes every sample’s percentage mean the
same thing.

## Study-wide, batch-specific or sample-specific gates

There are three ways to place a threshold when samples differ in
brightness:

| Gate | Calculated on | In AutoGating |
|----|----|----|
| Study-wide | Training samples from the whole study | Train once (the default) |
| Batch-specific | Training samples of each batch | [`define.gates.by.batch()`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md), or the **Batches** card on the Train page |
| Sample-specific | Each sample by itself | `model$application$mode.per.gate[[ name ]] <- "recalculate"`, or **Recalculate** on the Hierarchy page |

A brighter sample may have been stained more strongly, or its cells may
truly carry more of the protein. The threshold cannot know which. We
simulated both, to see what each kind of gate does to the result of a
study.

![Simulated studies: how many of 100 studies find a significant
difference between patients and controls. Top: there is no true
difference, so about 5 is right. Bottom: there is a true difference, and
the first column shows how often it can be found. Orange: false
findings. Blue: missed findings.](figures/Workflow/simulation.png)

Simulated studies: how many of 100 studies find a significant difference
between patients and controls. Top: there is no true difference, so
about 5 is right. Bottom: there is a true difference, and the first
column shows how often it can be found. Orange: false findings. Blue:
missed findings.

What we take from it:

- **Study-wide gates fail when a group has its own batch.** 77 to 78 of
  100 studies found a difference that was not there.
- **Batch-specific gates keep the biology when groups are balanced over
  batches** (70 of a possible 83 found). They lose it when patients have
  their own batch (4 of 87), because the disease is then removed
  together with the batch.
- **Sample-specific gates hide a true rise in expression** in every case
  (4 to 6 of about 85). They do well when the difference is in the
  number of positive cells and tubes vary at random (99).
- **When the two peaks are well separated, it hardly matters.** All
  three found 96.

So: batch-specific gates and balanced batches. These are simulations
with one marker, and the exact numbers depend on what we assumed.

## Training per batch

Name the batch of each sample in the `batch` column of the experiment
file. Make the model on all batches together and check it. Then train it
in each batch:

\
`shared`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model`` ``)`\
`models`` ``<-`` `[`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)`(`` ``fcs.setup``, ``ap``, ``shared`` ``)`\
[`compare.batch.gates`](https://drcytometer.github.io/AutoGating/reference/compare.batch.gates.md)`(`` ``models`` ``)`\
\
`gating`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``models``, ``ap`` ``)`

`models` is a list with one model per batch.
[`run.autogating()`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
gates each sample with the model of its batch and puts all samples in
the same tables.
[`compare.batch.gates()`](https://drcytometer.github.io/AutoGating/reference/compare.batch.gates.md)
lists the thresholds of the batches side by side, with those that moved
most at the top. Look at the training figures of these first. They are
in `figures/training`, in one folder per batch.

- **Every batch needs training samples**, marked in the
  `gate.calculation` column.
- **All batches share the same scales**, because they are read together.
  Medians are measured on the display scale and stay comparable.
- **Keep `batch` as a covariate in the statistics.** Training per batch
  reduces the batch difference. It does not remove it.

In the app, press **Calculate the gates in each batch** in the
**Batches** card of the Train page. The run then uses them. Any later
change of a gate removes the gates of the batches, so do this last.

### A new batch for a finished study

Save the checked model, and train it on the new batch when it arrives:

\
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)`(`` ``shared``, ``"blood.agmodel"``, ``panel`` ``)`\
\
`model``  ``<-`` `[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md)`(`` ``"blood.agmodel"``, ``panel`` ``)`\
`model``  ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model``, retrain ``=`` ``TRUE`` ``)`\
`gating`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`

Here `fcs.setup` and `ap` are those of the new batch. Use the scales of
the earlier batches
([`import.transform()`](https://drcytometer.github.io/AutoGating/reference/import.transform.md)),
or medians cannot be compared. In the app, load the saved model on the
Setup page and press **Calculate every gate** on the Train page.

### What it does on an example

We made 40 samples by drawing cells from the three samples (two donors)
of OMIP-069 version 2, and changed the staining intensity of each marker
in the second half to imitate a batch. Both batches have the same groups
and ages, so each population should have about the same mean in both.

![Mean of each population in batch 1 against batch 2. Left: gates
trained in batch 1 and used on both. Right: the same model trained again
in batch 2. Points on the line
agree.](figures/Workflow/fixed_or_retrained.png)

Mean of each population in batch 1 against batch 2. Left: gates trained
in batch 1 and used on both. Right: the same model trained again in
batch 2. Points on the line agree.

With the gates of batch 1, 20 of 100 populations differed by more than a
factor of two (in odds) between the batches. After training again in
batch 2 it was 8, and the typical (median) difference fell from 0.41 to
0.14 log2 odds. For example, CD57+ among conventional CD4 T cells went
from 1.7% against 7.3% to 1.7% against 1.5%. Training again helps most
populations but not all: some gates, such as HLA-DR on conventional CD4
T cells (6% against 24%), still came out differently in the two batches.

**This example understates the benefit.** All of its cells come from one
very stable data set, and our batch only makes each marker brighter or
dimmer by a fixed amount. Real batches also differ in background, in
spread between the dyes, in antibody lots and in the settings of the
cytometer. Expect training per batch to matter much more in most
studies.

### Always look at the figures

Training again can also make a gate worse. This happens to rare
populations and to markers without a clear negative population:

![The regulatory T-cell gate trained in batch 1. Left: the CD25
threshold has landed below nearly all cells, so cells without CD25 count
as regulatory T cells too (7.8%). Right: the gate after the correction
described below (6.4%).](figures/Workflow/look_at_the_figures.png)

The regulatory T-cell gate trained in batch 1. Left: the CD25 threshold
has landed below nearly all cells, so cells without CD25 count as
regulatory T cells too (7.8%). Right: the gate after the correction
described below (6.4%).

The calculation ran without an error, but the answer is wrong. The gate
is flagged `one-sided`, because only 27 of 42,805 cells lie below the
CD25 threshold.

When one gate fails in one batch, let that batch keep the gate of all
batches, which you checked, and train again. The gates below it are then
calculated on the right cells:

\
`models`` ``<-`` `[`define.gates.by.batch`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md)`(`` ``fcs.setup``, ``ap``, ``shared``,`\
`                                 keep ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`` batch1 ``=`` ``"CD4 Tconv & CD4 Treg"`` ``)`` ``)`

A name without a batch, `keep = "CD4 Tconv & CD4 Treg"`, keeps the gate
in every batch. This suits rare populations, which have too few cells in
a single batch.

In the example, the CD25 threshold of the checked model brings the
regulatory T cells from 7.8% to 6.4%. The model that was checked gave
6.0%.

In the app, click the gate in the **Batches** card, choose the batch and
press **Use the gate of all batches here**. Write down which gates you
changed.

## If you cannot balance the batches

Sometimes the samples are already recorded. Then:

- Compare groups within a batch where you can.
- Include the same reference sample in every batch in future. If a
  reference stained with each batch shows a shift, that shift is
  technical.
- Correct the intensities before gating with a method made for it, such
  as CytoNorm (Van Gassen et al. 2020), which uses such reference
  samples.
- Say in the paper that group and batch cannot be separated.

## References

- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)
- Van Gassen S, Gaudilliere B, Angst MS, Saeys Y, Aghaeepour N (2020).
  CytoNorm: a normalization algorithm for cytometry data. *Cytometry A*
  97:268-278.
  [doi:10.1002/cyto.a.23904](https://doi.org/10.1002/cyto.a.23904)
