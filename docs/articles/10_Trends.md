# 10 Trends

Some questions are not about groups. Does a population change with age,
with the dose of a drug, or with days after vaccination?
[`trend.statistics()`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)
tests every population and marker against a number.

**Do not cut a number into groups** such as young and old. It throws
away information, and the result depends on where you cut.

The figures use the simulated cohort described in [Comparing
Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md),
where we planted the changes with age.

## Running it

\
`trend`` ``<-`` `[`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)`(`\
`    ``gating``, ``samples``,`\
`    variable   ``=`` ``"age"``,`\
`    unit       ``=`` ``"years"``,`\
`    covariates ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"batch"``, ``"group"`` ``)``,`\
`    output.dir ``=`` ``"trend"`\
`)`\
\
[`head`](https://rdrr.io/r/utils/head.html)`(`` `[`subset`](https://rdrr.io/r/base/subset.html)`(`` ``trend``$``frequencies``$``table``, ``significant`` ``)`` ``)`

In the app, choose **Trend with a number** on the Results page.

You need at least 6 samples, and more is much better. The samples should
cover the range evenly. Three old people among thirty young ones decide
the result by themselves.

## A straight line or a curve

Two questions are asked of every population:

- **Slope:** does it rise or fall steadily?
- **Curve:** does it change in any smooth way, including a rise followed
  by a fall?

![CD57+ NK cells rise steadily with age. Each point is a
sample.](figures/Trends/plot_cd57.png)

CD57+ NK cells rise steadily with age. Each point is a sample.

![Gamma-delta T cells rise until about 46 years and then fall. The slope
alone would miss it (FDR 0.13), and the curve finds it (FDR
0.008).](figures/Trends/plot_gd.png)

Gamma-delta T cells rise until about 46 years and then fall. The slope
alone would miss it (FDR 0.13), and the curve finds it (FDR 0.008).

A result is called when the slope or the curve is significant and it
explains at least 10% of what the covariates leave over (partial
R-squared). The column `called.by` says which of the two found it.

19 of 101 populations were called. Among them are four of the five
changes we planted: naive CD8 T cells fall, TEMRA cells rise, NK cells
gain CD57, and gamma-delta T cells peak in the middle. The fifth, a
small fall in naive CD4 T cells, was missed (FDR 0.17). Others follow
from these. For example, naive CD8 T cells carry CD27 and CD28, so both
fall as well. Alpha-beta T cells are the mirror image of gamma-delta T
cells, because the two add up to all T cells.

## All results at once

![Every population. Horizontal: slope per year. Vertical: strength of
evidence for any change. The diamonds were found only by the
curve.](figures/Trends/trend_frequencies_volcano.png)

Every population. Horizontal: slope per year. Vertical: strength of
evidence for any change. The diamonds were found only by the curve.

![The called populations as a heat map over age, sorted by shape. Red:
high for this population. Blue:
low.](figures/Trends/trend_frequencies_trajectories.png)

The called populations as a heat map over age, sorted by shape. Red:
high for this population. Blue: low.

![The same curves grouped by
shape.](figures/Trends/trend_frequencies_patterns.png)

The same curves grouped by shape.

These curves are scaled so that their shapes can be compared. They do
not show how large a change is. For that, see the figure of each
population.

## Settings

| Argument | Use it for |
|----|----|
| `scale = "log2"` | Doses and dilutions that go up in steps of two or ten |
| `shape = "points"` | A few time points with no expected shape. Each is compared freely. Chosen by itself for a designed time course. |
| `df` | How flexible the curve is. 2 (the default) allows one bend. Use 3 or more only with many samples. |
| `pairing.column` | People sampled several times |
| `interaction = TRUE`, `group.column` | Is the trend different in the two groups? |
| `min.r2` | The smallest share explained that counts |

**Repeated samples.** When each person is followed over time, give
`pairing.column`. The test then asks what happens within people. Without
it, five samples of one person count as five people.

**Does the trend differ between groups?**

\
`trend`` ``<-`` `[`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md)`(`` ``gating``, ``samples``, variable ``=`` ``"age"``, unit ``=`` ``"years"``,`\
`                           group.column ``=`` ``"group"``, reference ``=`` ``"control"``,`\
`                           interaction ``=`` ``TRUE``, covariates ``=`` ``"batch"`` ``)`

This needs more samples than a single trend, because it compares two
slopes.

## Be careful with

- **Variables that go together.** If the patients are older, a trend
  with age may be a difference between patients and controls. The
  function lists columns that are related to the variable in
  `trend$related`. In the example, group and age are balanced.
- **The ends of the curve.** There is little data there, and the band is
  widest.
- **Cross-sectional data.** Forty people of different ages are not one
  person growing old. The trend describes differences between people.

## Next

[`trend.enrichment()`](https://drcytometer.github.io/AutoGating/reference/trend.enrichment.md)
asks whether a whole immune state follows the number. See [Flow Set
Enrichment](https://drcytometer.github.io/AutoGating/articles/11_Flow_set_enrichment.md).
