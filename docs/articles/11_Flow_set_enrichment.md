# 11 Flow Set Enrichment

A single population may change too little to be significant by itself.
If ten related populations and markers all move in the direction
expected of, say, T-cell exhaustion, that is evidence too. **Flow set
enrichment analysis (FSEA)** adds this up. It is gene set enrichment
analysis (Subramanian et al. 2005) with cell populations and markers in
place of genes.

The figures use the simulated cohort described in [Comparing
Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md).
The change we planted is one that resembles CD8 T-cell exhaustion.

## The library of immune states

An **immune state** is a list of changes that go together. This is part
of CD8 T-cell exhaustion:

| Cell type  | Marker | Expected |
|------------|--------|----------|
| CD8 T cell | PD-1   | up       |
| CD8 T cell | TIGIT  | up       |
| CD8 T cell | CD39   | up       |
| CD8 T cell | LAG-3  | up       |
| CD8 T cell | CD127  | down     |

AutoGating comes with a library for human and one for mouse cells. Each
line cites the paper it comes from.

**The library is a draft.** It has not been reviewed by immunologists
line by line. Read the lines of a state and their sources before you
build a conclusion on it. You can use your own library instead (see
below).

\
`library`` ``<-`` `[`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)`(`` ``"human"`` ``)`\
[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``library``, ``immune_state`` ``==`` ``"CD8 T-cell exhaustion"``,`\
`        select ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``cell_type``, ``marker``, ``direction``, ``citation`` ``)`` ``)`

## Running it

First check that your populations are recognised:

\
`matched`` ``<-`` `[`match.immune.states`](https://drcytometer.github.io/AutoGating/reference/match.immune.states.md)`(`` ``gating`` ``)`\
`matched``$``cell.types`

Populations are recognised by their name, and by the population they are
gated from. If one is wrong or missing, correct it with the `cell.types`
argument, or in the table on the Enrichment page of the app.

\
`enriched`` ``<-`` `[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)`(`\
`    ``gating``, ``samples``,`\
`    group.column ``=`` ``"group"``,`\
`    reference    ``=`` ``"control"``,`\
`    covariates   ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"batch"``, ``"age"`` ``)``,`\
`    output.dir   ``=`` ``"enrichment"`\
`)`\
[`write.enrichment.figures`](https://drcytometer.github.io/AutoGating/reference/write.enrichment.figures.md)`(`` ``enriched``, ``"enrichment"`` ``)`

You need **at least 30 samples, with 10 or more in each group**. A state
is tested if at least 5 of its features were measured, so a panel must
contain the markers. In the example, 16 of the 31 states could be
tested.

## Reading the result

![Each row is a state. Red: gained in patients. Blue: lost. A black ring
marks an FDR below 0.05. The size shows how many of the features carry
the result.](figures/FSEA/states.png)

Each row is a state. Red: gained in patients. Blue: lost. A black ring
marks an FDR below 0.05. The size shows how many of the features carry
the result.

Click on one state in the app, or open its two figures:

![Running score of CD8 T-cell exhaustion. All measured features are
ranked from the largest rise to the largest fall. Features expected to
fall are turned over first, so that a feature that behaves as expected
is always on the
left.](figures/FSEA/enrichment_patient_vs_control_CD8_T_cell_exhaustion_running_sum.png)

Running score of CD8 T-cell exhaustion. All measured features are ranked
from the largest rise to the largest fall. Features expected to fall are
turned over first, so that a feature that behaves as expected is always
on the left.

![The features behind the score. All six moved as the library
expects.](figures/FSEA/enrichment_patient_vs_control_CD8_T_cell_exhaustion_members.png)

The features behind the score. All six moved as the library expects.

The most important columns of `enriched$states`:

| Column | Meaning |
|----|----|
| `NES` | Normalised enrichment score. Positive: gained in the group. Negative: lost. |
| `adj.P.Val` | False discovery rate of the score. **Start here.** |
| `n.tested` | How many features were measured |
| `leading.edge` | The features that carry the result |
| `self.adj.P.Val` | Do the features of the state change at all? |
| `camera.adj.P.Val` | Do they change more than the other features? |

## One change, several states

We planted one state, but seven were significant:

| State                                   | NES  | Features | FDR   |
|-----------------------------------------|------|----------|-------|
| CD8 T-cell exhaustion                   | 1.5  | 6        | 0.010 |
| Tissue-resident memory T-cell signature | 1.6  | 5        | 0.010 |
| Stem-like memory T-cell state           | -1.6 | 5        | 0.010 |
| Naive lymphocyte predominance           | -1.8 | 10       | 0.010 |
| Acute CD8 T-cell activation             | 1.6  | 7        | 0.010 |
| CD8 T-cell terminal differentiation     | 1.6  | 10       | 0.016 |
| MAIT-cell activation                    | 1.7  | 7        | 0.021 |

This is not a fault of the test. **States share features.** PD-1 on CD8
T cells rises in exhaustion and in acute activation, and CD127 falls in
both and in the loss of stem-like cells. The cells that we chose for
high PD-1 and CD39 also differ in other markers.

So read the result as “the CD8 T cells have changed in this direction”,
and use the leading edge to say what changed:

1.  Look at the leading edge of each significant state.
2.  If two states rest on the same features, they are one finding.
3.  Ask which measured feature would tell them apart. Acute activation
    has CD38 and HLA-DR, and exhaustion has CD39 and TIGIT.

## Enrichment along a number

[`trend.enrichment()`](https://drcytometer.github.io/AutoGating/reference/trend.enrichment.md)
does the same for age, dose or time:

\
`ageing`` ``<-`` `[`trend.enrichment`](https://drcytometer.github.io/AutoGating/reference/trend.enrichment.md)`(`` ``gating``, ``samples``, variable ``=`` ``"age"``, unit ``=`` ``"years"``,`\
`                            covariates ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"batch"``, ``"group"`` ``)``, output.dir ``=`` ``"trend_enrichment"`` ``)`

![States that follow age in the example. None has an FDR below
0.05.](figures/FSEA/trend_states.png)

States that follow age in the example. None has an FDR below 0.05.

Although twenty single populations changed with age, no state reached an
FDR of 0.05. The loss of naive lymphocytes and the maturation of NK
cells came closest (0.06). Enrichment asks if the state stands out from
the rest, which is harder when many other features change too. The
column `self.adj.P.Val`, which only asks if the state’s own features
change, is below 0.01 for both.

If the changes may rise and then fall, look at `any.adj.P.Val`, which
allows any shape.

## Your own library

The library is a CSV file. Copy the one that comes with the package and
change it:

\
[`write.csv`](https://rdrr.io/r/utils/write.table.html)`(`` `[`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)`(`` ``"human"`` ``)``, ``"my_library.csv"``, row.names ``=`` ``FALSE`` ``)`\
\
`mine``     ``<-`` `[`enrichment.library`](https://drcytometer.github.io/AutoGating/reference/enrichment.library.md)`(`` file ``=`` ``"my_library.csv"`` ``)`\
`enriched`` ``<-`` `[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)`(`` ``gating``, ``samples``, library ``=`` ``mine``, reference ``=`` ``"control"`` ``)`

[`enrichment.cell.types()`](https://drcytometer.github.io/AutoGating/reference/enrichment.cell.types.md)
lists the names that the column `cell_type` can hold. **Write the
library before you see the data.** A list of the features that changed
will always be enriched.

## Be careful with

- **Small studies.** With fewer samples than the minimum there are too
  few ways of shuffling the labels, and the function stops.
- **Batches.** Give the batch as a covariate, as in the statistics.
- **Untested states.** A state that could not be tested is not a state
  that did not change. The `note` column gives the reason.
- **Names.** “Exhaustion” here means that these markers moved together.
  Function has to be measured by other means.

## Next

FSEA asks if a state is higher in one group.
[Coherence](https://drcytometer.github.io/AutoGating/articles/12_Coherence.md)
asks if its features rise and fall together from person to person.

## References

- Subramanian A, Tamayo P, Mootha VK, Mukherjee S, Ebert BL, Gillette
  MA, et al. (2005). Gene set enrichment analysis: a knowledge-based
  approach for interpreting genome-wide expression profiles. *PNAS*
  102:15545-15550.
  [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102)
- Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting
  for inter-gene correlation. *Nucleic Acids Res* 40:e133.
  [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461)
