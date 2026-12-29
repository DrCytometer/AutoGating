# 08 Checking the Gates

A calculated gate is repeatable, but it can still be in the wrong place.
There are four checks. The first is the one you should never skip.

| Check | Finds | When |
|----|----|----|
| Training figures | A threshold in the wrong place | After every training |
| Stability between donors | A gate that depends on who was in the training | After training |
| FMO controls | Too many or too few positive cells | For the markers that matter |
| Gate status and sample quality | Samples where a gate or the sample itself is poor | After the run |

## 1. Look at the training figures

[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
draws every gate on the training events in `figures/training`, numbered
in the order of the hierarchy. In the app they are on the Hierarchy
page, and **Draw every gate** on the Train page shows them together.

What to look for:

- A threshold **through the middle of a population**. Often a mixture
  fitted to one peak: use `robust_tail`.
- A threshold **beyond all cells**, or before all of them. Often the
  marker has no negative cells in this parent: calculate it on another
  population, or set it by hand.
- **A population missing further down** the hierarchy. The gate above it
  was too strict.
- **A very small parent.** With fewer than a few hundred events a
  threshold is mostly chance.

[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
also prints what it changed:

    8 threshold(s) moved because they cut into a population below:
      Leukocyte, CD45 by -0.15 (cDC: 64% lost before, 3% after)
      HLA-DR+CD14-, CD14 by +0.12 (cDC: 7% lost before, 0% after)
      ...
    19 gate(s) had a threshold method changed to fit the cells rather than the expected expression (see the gate status).
    1 gate(s) took their tail threshold from a larger population above (see the gate status).

The first line says that conventional dendritic cells (cDC) carry less
CD45 than lymphocytes do, and that two thirds of them would have been
lost. This is called backgating and is done for models made from
population names (see [How the Maths
Works](https://drcytometer.github.io/AutoGating/articles/14_How_the_maths_works.md)).

## 2. Stability between donors

The training donors are divided into two halves, and every gate is
calculated on each half. **Overlap** compares the cells that the two
versions select. An overlap of 1 means the same cells, and 0 means none
in common.

[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
does this for `ap$stability.splits` random divisions. You can also run
it on its own:

\
`ts``     ``<-`` `[`training.set`](https://drcytometer.github.io/AutoGating/reference/training.set.md)`(`` ``fcs.setup``, ``ap`` ``)`\
`stable`` ``<-`` `[`gate.stability`](https://drcytometer.github.io/AutoGating/reference/gate.stability.md)`(`` ``model``, ``ts``, n.splits ``=`` ``10`` ``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(`` ``stable``[`` , `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"gate"``, ``"channel"``, ``"n.events"``, ``"overlap"``, ``"overlap.worst"``, ``"flag"`` ``)`` ``]`` ``)`

The least stable gates come first. In our 40-sample example (20 training
samples, 3 divisions):

| Gate | Channel | Events | Overlap (median) | Overlap (worst) | Flag |
|----|----|----|----|----|----|
| CD4 Tconv CXCR5 | CXCR5 | 8,192 | 0.45 | 0.44 | unstable |
| NK NKG2D | NKG2D | 8,192 | 0.97 | 0.47 | unstable |
| CD56bright NK & CD56dim NK | CD56 | 8,192 | 0.90 | 0.47 | unstable |
| Transitional B cell | CD38 | 5,052 | 0.57 | 0.56 |  |
| CD27+CD38+ B cell | CD38 | 5,052 | 0.58 | 0.58 |  |
| *(93 more)* |  |  |  | 0.66 or higher |  |

A gate is flagged as unstable if the worst overlap is below 0.5. The
first one, CXCR5 on conventional CD4 T cells, is unstable in most
divisions: few cells are positive and they are dim, so a small shift of
the threshold changes who is counted. The next two came out differently
in one division of three, which the median shows. More training samples
or more events per sample help. So does a threshold copied from a larger
population. A threshold can also be fixed by hand after looking at the
figure.

**A stable gate can still be wrong.** If both halves of the donors lead
to the same mistake, the overlap is high. Stability also says nothing
about batches that were not in the training.

[`define.gates()`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
therefore also reports a calculated threshold with less than 0.1% of the
parent on one side, and flags the gate `one-sided`. This is how it
reported the regulatory T-cell gate that failed in batch 1 (see
[Training Samples and
Batches](https://drcytometer.github.io/AutoGating/articles/07_Training_and_batches.md)):

    Gate 'CD4 Tconv & CD4 Treg': only 27 of 42805 cells lie below the CD25 threshold. Check its figure.

This is a reason to look and not proof of a mistake. A marker that is
truly absent from the parent gives the same message. Nothing is changed
in the gate, and parents with fewer than 1,000 cells are not judged.

## 3. Compare with FMO controls

An FMO (fluorescence minus one) control has every dye except one, and so
shows where cells without the marker lie.

**Calculate the threshold on the full stains. Then count how many
control cells lie above it.** If the threshold were calculated on the
control, the control could not show that it is wrong.

Put the FMO files in an experiment file with `gate.calculation` set to
`FALSE`, and gate them with the finished model:

\
`controls`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fmo.setup``, ``model``, ``ap`` ``)``$``population.table`\
[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``controls``, ``sample`` ``==`` ``"FMO CD39"`` ``&`` ``key`` ``==`` ``"CD8 CD39/CD39+"``,`\
`        select ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``n.parent``, ``n.events``, ``fraction.of.parent`` ``)`` ``)`

As a guide, up to 0.5% of control cells above the threshold is good.
More than 1% means the threshold is low for this population. If hardly
any control cells are above but many stained cells just below look
positive, it is high. See the examples in [Threshold
Algorithms](https://drcytometer.github.io/AutoGating/articles/06_Threshold_algorithms.md).

An FMO control lacks only the one dye. It shows spread from the other
dyes, but not unspecific binding of the antibody, and not a difference
in staining between batches.

## 4. Gate status and sample quality

After the run, `gating$status` has one row for every gate in every
sample. `source` says where the threshold came from, and `flag` marks a
problem:

| Flag | Meaning |
|----|----|
| `drift` | The gate was recalculated on the sample and moved far from the trained position. |
| `failed` | It could not be calculated on this sample, and the trained one was used. |
| `skipped`, `not trained` | There were no cells, or no trained gate. |
| `few events` | The parent had few cells. |

The drift flag says that a threshold moved. It cannot say whether the
staining changed or the cells did. With fixed gates, the default,
nothing is recalculated and there is no drift to report.

[`sample.qc()`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md)
checks the samples themselves:

\
`quality`` ``<-`` `[`sample.qc`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md)`(`` ``gating``, ``ap``, ``panel`` ``)`

It reports the share of events removed by time cleaning and the share of
viable cells, and flags samples with less than 50% viable cells, more
than 20% removed, or a value far from the other samples (more than three
median absolute deviations, with five samples or more).

Finally, draw the gates on the samples for the markers in your paper.
Set `ap$figure.samples <- TRUE` before the run, or tick **Draw every
gate for every sample** on the Run page.

## Correcting a gate

In R, change the definition and train again:

\
`gate`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(`` `[`vapply`](https://rdrr.io/r/base/lapply.html)`(`` ``model``$``gate.definitions``, ``function``(`` ``g`` ``)`` ``g``$``gate.name``, ``""`` ``)`` ``==`` ``"CD8 PD1"`` ``)`\
\
`model``$``gate.definitions``[[`` ``gate`` ``]``]``$``algorithm``                  ``<-`` ``"robust_tail"`\
`model``$``gate.definitions``[[`` ``gate`` ``]``]``$``gate.param``$``tail.fraction``   ``<-`` ``0.01``   ``# less strict`\
`# or a threshold by hand, on the display scale from 0 to 1`\
`model``$``gate.definitions``[[`` ``gate`` ``]``]``$``gate.param``$``fixed.threshold.x`` ``<-`` ``0.45`\
\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model``, retrain ``=`` ``TRUE`` ``)`

In the app, select the gate on the Hierarchy page, change its settings
or click the figure where the threshold should be, and press **Apply**.
**Undo** takes it back. Gates set by hand are kept when you train again.
