# 09 Comparing Groups

After the run you have a table of percentages for every population in
every sample.
[`differential.statistics()`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
asks which of them differ between groups: patients against controls,
treated against untreated, or before against after.

## The example data

**This cohort is simulated.** We made 40 samples of 30,000 cells each by
drawing cells at random from the three samples, of two donors, in
version 2 of OMIP-069 (Park et al. 2024). Twenty are called patients. We
chose what differs: patients have more CD8 T cells with PD-1 and CD39,
fewer with CD127, and fewer B cells. Several populations change with an
invented age from 22 to 78 years. Half of the samples have altered
staining, to imitate a second batch. The statistics can therefore be
checked against what we put in. They say nothing about any disease.

This cohort is used on this page and the next four.

## Before you start: what is a replicate?

The unit of replication is the **person or animal**, not the cell and
not the tube. A million cells from three people are still three people.
The tests here compare samples, and use the cells only to measure each
sample.

- You need at least 3 samples per group. That is the minimum for a
  calculation, not a recommendation.
- If one person gave several samples, say so with `pairing.column`.
- Decide on the comparison before looking at the results.

## Running it

The sample table has one row per sample, in the same names as the run:

    sample,group,batch,age
    S01,control,batch1,25
    S02,control,batch1,66
    S21,patient,batch1,40

\
`samples`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`` ``"samples.csv"`` ``)`\
\
`stats`` ``<-`` `[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)`(`\
`    ``gating``, ``samples``,`\
`    group.column ``=`` ``"group"``,`\
`    reference    ``=`` ``"control"``,`\
`    covariates   ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"batch"``, ``"age"`` ``)``,`\
`    output.dir   ``=`` ``"differential"`\
`)`

Tables and figures are written to `differential`, and `stats` holds the
same results in R. In the app, choose the group column, the reference
and the columns to adjust for on the Results page, and press **Run the
statistics**.

| Argument | Use it for |
|----|----|
| `reference` | The group the others are compared with |
| `contrast.mode = "pairwise"` | Compare every pair of groups |
| `pairing.column` | Several samples of one person, such as before and after |
| `covariates` | Columns to allow for, such as batch, age or sex |
| `fc.threshold` | The smallest difference that matters to you (see below) |
| `run.counts = TRUE` | Test numbers of cells as well as shares |
| `run.markers = FALSE` | Leave out the marker medians |
| `run.variance = TRUE` | ANOVA: test every variable, and show what explains the variation |

## Reading the result

![The significant populations. The colour is the difference in log2
odds, red where patients have
more.](figures/Statistics/frequency_effects.png)

The significant populations. The colour is the difference in log2 odds,
red where patients have more.

![The same populations in each sample. Look at this figure before
believing a p-value.](figures/Statistics/frequency_groups.png)

The same populations in each sample. Look at this figure before
believing a p-value.

\
`found`` ``<-`` `[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``stats``$``frequencies``, ``significant`` ``)`\
`found``[`` `[`order`](https://rdrr.io/r/base/order.html)`(`` ``found``$``P.Value`` ``)``, `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"feature"``, ``"logFC"``, ``"SE"``, ``"P.Value"``, ``"adj.P.Val"`` ``)`` ``]`

| Population | Difference (log2 odds) | Standard error | p | FDR |
|----|----|----|----|----|
| PD-1+ of CD8 effector memory | 1.60 | 0.23 | 0.00001 | 0.001 |
| CD39+ of CD8 T cells | 1.47 | 0.22 | 0.00004 | 0.002 |
| CD127+ of CD8 effector memory | -1.12 | 0.16 | 0.0002 | 0.007 |
| CD39+ of CD8 effector memory | 1.02 | 0.14 | 0.0003 | 0.008 |
| PD-1+ of CD8 T cells | 1.34 | 0.23 | 0.0004 | 0.008 |
| *CD127+ of CD8 T cells* | *-0.92* | *0.16* | *0.006* | *0.095* |

- **The difference** (`logFC`) is in log2 odds within the parent
  population. The odds are the cells inside divided by the cells
  outside. A value of 1 means the odds doubled: from 10% to 18%, or from
  50% to 67%.
- **p** is the chance of a difference this large above the threshold if
  there is none.
- **FDR** (`adj.P.Val`, false discovery rate) allows for having tested
  many populations. Among the results with FDR below 0.05, about 5% are
  expected to be false.

The planted changes in PD-1 and CD39 were found. The fall in CD127 was
found on the effector memory cells but just **missed** on all CD8 T
cells. The B cells were missed too, because their change (-0.42) was
smaller than the threshold.

A result that is not significant does not show that there is no
difference.

## Why there is a minimum difference

With many samples, even a tiny and unimportant difference becomes
significant. So the test does not ask “is there any difference?” but
“**is the difference larger than 0.5 log2 odds?**” (from 10% to about
14%). This is the TREAT method (McCarthy and Smyth 2009).

Change it with `fc.threshold`, or set `use.treat = FALSE` for the
ordinary test. Choose this before you see the results.

## Marker medians

The function also compares how bright each marker is on each population
(`stats$markers`). The difference is in display units, where the whole
axis runs from 0 to 1, and the smallest difference that counts is 0.03.

Use medians when the whole population shifts, and percentages when some
cells switch from negative to positive. Medians are more easily changed
by staining and by the instrument.

There are thousands of pairs of marker and population. To limit false
findings, the test first asks which populations have any marker that
changes, and then which markers within these (Benjamini and Bogomolov
2014). Populations with fewer than 20 cells in a sample, or a median of
less than 30, are left out. The notes say which.

## Paired samples

When the same people were sampled twice, tell the function who is who:

\
`stats`` ``<-`` `[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)`(`` ``gating``, ``samples``, group.column ``=`` ``"visit"``,`\
`                                  reference ``=`` ``"before"``, pairing.column ``=`` ``"donor"`` ``)`

Each person is then compared with themself, and the differences between
people drop out. This is often worth more than doubling the number of
samples.

## Numbers of cells

A share can change because its own cells change or because the others
do. If T cells double, the percentage of B cells falls although no B
cell was lost. With `run.counts = TRUE` the numbers of cells are tested
against a reference population that you choose:

\
`stats`` ``<-`` `[`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)`(`` ``gating``, ``samples``, group.column ``=`` ``"group"``, reference ``=`` ``"control"``,`\
`                                  run.counts    ``=`` ``TRUE``,`\
`                                  counts.anchor ``=`` `[`anchor.population`](https://drcytometer.github.io/AutoGating/reference/anchor.population.md)`(`` ``model``$``gate.definitions``, ``panel`` ``)`` ``)`

True concentrations (cells per microlitre) need counting beads or a
known volume.

## Combinations of markers

T cells that make several cytokines at once often behave differently
from those that make one. The run can count every combination of two to
eight markers on the same parent population, for example the eight
combinations of IFNg, IL-2 and TNF. Choose them before the run:

\
`model``  ``<-`` `[`add.combinations`](https://drcytometer.github.io/AutoGating/reference/add.combinations.md)`(`` ``model``, `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"IFNg+ CD8/IFNg+ CD8"``, ``"IL-2+ CD8/IL-2+ CD8"``, ``"TNF+ CD8/TNF+ CD8"`` ``)``, name ``=`` ``"CD8"`` ``)`\
`gating`` ``<-`` `[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)`(`` ``fcs.setup``, ``model``, ``ap`` ``)`\
\
`stats``  ``<-`` `[`combination.statistics`](https://drcytometer.github.io/AutoGating/reference/combination.statistics.md)`(`` ``gating``, ``samples``, group.column ``=`` ``"group"``, reference ``=`` ``"control"`` ``)`\
[`combination.figure`](https://drcytometer.github.io/AutoGating/reference/combination.figure.md)`(`` ``gating``, `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`` ``samples``$``group``, ``samples``$``sample`` ``)``, name ``=`` ``"CD8"``, stats ``=`` ``stats`` ``)`

Populations are written as gate and population, as in the first column
of the table of percentages. Each marker needs a gate of its own below
the same parent, which is what gates built from marker names have. In
the app, choose the markers in the **Marker combinations** card of the
Train page. The Results page shows the figure and tests the combinations
with the other statistics.

![Cytokines of stimulated lymph node CD8 T cells from three control and
three scurfy mice, which lack regulatory T cells. Each dot is a mouse,
each bar the median. The star marks combinations that differ. Data:
Burton, Dooley and Liston,
doi:10.5281/zenodo.25788352.](figures/Statistics/marker_combinations.png)

Cytokines of stimulated lymph node CD8 T cells from three control and
three scurfy mice, which lack regulatory T cells. Each dot is a mouse,
each bar the median. The star marks combinations that differ. Data:
Burton, Dooley and Liston, <doi:10.5281/zenodo.25788352>.

Every cell is in exactly one combination, so the shares add up to 100%.
When one rises, others have to fall. Read the combinations of a parent
together, not one by one.

## ANOVA: what explains the variation?

An analysis of variance (ANOVA) looks at all columns of the sample table
together: the group, the person, and each covariate such as batch or
age. Set `run.variance = TRUE`, or tick **ANOVA: what explains the
variation** below **Counts too** on the Results page. For every
population and marker median it gives:

- a test of each variable, allowing for the others, with its false
  discovery rate. It is a moderated F test (a likelihood ratio test for
  the person), so it also answers whether three or more groups differ at
  all. Several samples from one person are allowed for with
  `pairing.column`;
- the share of the variation that goes with each variable.

The ANOVA divides the variation between samples among the columns of the
sample table. For three populations of the example:

| Population                        | Group | Batch | Age | Unexplained |
|-----------------------------------|-------|-------|-----|-------------|
| PD-1+ of CD8 T cells              | 61%   | 0%    | 1%  | 38%         |
| PD-1+ of regulatory T cells       | 14%   | 46%   | 0%  | 36%         |
| PD-1+ of conventional CD4 T cells | 0%    | 2%    | 7%  | 91%         |

The rest, up to 100%, is a group difference that is not the same in both
batches. For the regulatory T cells the batch explains more than
anything else. **This is after training the gates again in each batch.**
With dim markers such as PD-1, a small shift of the threshold moves many
cells. This is why `batch` belongs in `covariates`, and why each group
has to be in each batch.

## Common mistakes

- **Every patient in one batch.** Adding `batch` as a covariate cannot
  help then. The function stops, because group and batch are the same
  thing.
- **Tubes counted as people.** Use `pairing.column`.
- **Many covariates with few samples.** Each one costs information. Keep
  to those you know to matter.
- **Trying gates until the result is significant.** Fix the gates before
  testing.

## References

- Benjamini Y, Bogomolov M (2014). Selective inference on multiple
  families of hypotheses. *J R Stat Soc B* 76:297-318.
  [doi:10.1111/rssb.12028](https://doi.org/10.1111/rssb.12028)
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate:
  a practical and powerful approach to multiple testing. *J R Stat Soc
  B* 57:289-300.
  [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- McCarthy DJ, Smyth GK (2009). Testing significance relative to a
  fold-change threshold is a TREAT. *Bioinformatics* 25:765-771.
  [doi:10.1093/bioinformatics/btp053](https://doi.org/10.1093/bioinformatics/btp053)
- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)
- Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015).
  limma powers differential expression analyses for RNA-sequencing and
  microarray studies. *Nucleic Acids Res* 43:e47.
  [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
