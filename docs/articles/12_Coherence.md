# 12 Coherence

Suppose exhaustion is a real programme in your samples. Then a person
with more PD-1+ cells should also have more TIGIT+ and CD39+ cells, and
fewer CD127+ cells. The features of the state rise and fall **together**
from person to person. Coherence measures this.

It answers a different question from enrichment:

|  | Asks | Example answer |
|----|----|----|
| [Enrichment](https://drcytometer.github.io/AutoGating/articles/11_Flow_set_enrichment.md) | Is the state higher in one group? | Patients have more exhaustion |
| Coherence | Do its features vary together within a group? | In patients the markers of exhaustion go together, in controls they do not |

A state can be enriched but not coherent, if each marker rises for its
own reason. It can be coherent and not enriched, if it varies among
people in both groups alike.

## Running it

Coherence starts from the result of the enrichment:

\
`coherence`` ``<-`` `[`state.coherence`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md)`(`\
`    ``gating``, ``samples``, ``enriched``,`\
`    group.column ``=`` ``"group"``,`\
`    covariates   ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"batch"``, ``"age"`` ``)``,`\
`    output.dir   ``=`` ``"coherence"`\
`)`\
[`write.coherence.figures`](https://drcytometer.github.io/AutoGating/reference/write.coherence.figures.md)`(`` ``coherence``, ``"coherence"`` ``)`

In the app, run the enrichment and then press **Test the coherence** on
the same page.

You need **at least 20 samples in each group**. With fewer than 40, only
large differences between groups can be found, and the function says so.

## Reading the result

![Coherence of each state in the two groups of the simulated cohort,
with 95% intervals. 1: the features rise and fall in step. 0: they are
unrelated. Below 0: they move against the expected
pattern.](figures/Coherence/coherence_states_1.png)

Coherence of each state in the two groups of the simulated cohort, with
95% intervals. 1: the features rise and fall in step. 0: they are
unrelated. Below 0: they move against the expected pattern.

CD8 T-cell exhaustion has a coherence of 0.80 in patients and 0.84 in
controls. We planted one hidden score per person, high or low, that
drives PD-1, CD39 and CD127 in every sample, so this is what should be
found. The groups do not differ (FDR 0.64), and should not, because the
hidden score works in the same way in both.

The star marks one state that does differ, naive lymphocyte predominance
(FDR 0.014). We planted no such difference. Both values are close to
zero (-0.05 and 0.13), so its features hardly move together in either
group. Look at the values and not only at the star.

Together with the enrichment, the reading is: *the exhaustion markers
vary as one programme in everybody, and patients have more of it.*

| Column of `coherence$coherence` | Meaning |
|----|----|
| `coherence.group`, `coherence.baseline` | Coherence in each group |
| `low.group`, `high.group` | 95% interval |
| `difference`, `P.Value`, `adj.P.Val` | Do the groups differ? |
| `n.used`, `n.pairs` | Features and pairs of features that the value rests on |

## What is left out, and why

- **Pairs that must be related.** The percentages of two populations
  with the same parent add up to 100%, so when one rises the other
  falls. Such pairs say nothing about biology and are not counted.
- **Noisy features.** A percentage measured on a few cells varies by
  chance. Features with a reliability below 0.3 are dropped.
  `coherence$members` shows which, and why.
- **Background.** A sample that stains brightly does so for many
  markers. The part of each marker that also shows on cells that should
  not carry it is taken out first, where there are such cells
  (`background = TRUE`).
- **Covariates.** Batch and age are taken out. A batch would otherwise
  make unrelated features rise together.

## The network of states

![States that rise and fall together. Red lines: together. Blue: one
rises as the other falls. The size of a circle is the coherence of the
state. Left: controls. Right:
patients.](figures/Coherence/coherence_network_1.png)

States that rise and fall together. Red lines: together. Blue: one rises
as the other falls. The size of a circle is the coherence of the state.
Left: controls. Right: patients.

A line joins two states whose scores are correlated within the group. In
the controls, exhaustion and the stem-like state are joined by a blue
line: people with more of one have less of the other (correlation
-0.65). In the patients the correlation is weaker (-0.32) and not
significant, so there is no line. That does not show that the groups
differ: compared directly, they do not (FDR 0.95). Two states that share
features are compared on the features that they do not share, but
related markers can still link them.

The network describes these samples. A line is a correlation and not a
cause.

## Be careful with

- **Small groups.** The intervals are wide with 20 samples per group. Do
  not read a difference from two dots whose intervals overlap.
- **Mixed groups.** If “patients” are two different diseases, the
  difference between them makes features rise together.
- **Low coherence** may mean that the state is no single programme, that
  the markers are poorly measured, or that people do not differ enough.
  The figure does not tell which.
- **The library is a draft**, as for the enrichment.
